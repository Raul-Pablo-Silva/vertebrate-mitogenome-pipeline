import argparse
import csv
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from subprocess import CalledProcessError

from Bio import Entrez, SeqIO

env_bin = str(Path(sys.executable).resolve().parent)
if env_bin not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = env_bin + os.pathsep + os.environ.get("PATH", "")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download GenBank sequences, build combined reference.gb, and download paired SRA reads compressed with parallel-fastq-dump --gzip."
    )
    parser.add_argument(
        "--manifest",
        type=str,
        default="manifest/sampling.csv",
        help="Manifest path (default: manifest/sampling.csv)",
    )
    parser.add_argument(
        "--references",
        type=str,
        default="manifest/references.csv",
        help="Reference GenBank manifest path (default: manifest/references.csv)",
    )
    parser.add_argument(
        "--rebuild_references",
        action="store_true",
        help="Force rebuilding data/references/reference.gb even if it already exists",
    )
    parser.add_argument(
        "--email",
        type=str,
        default="d2026008820@unifei.edu.br",
        help="E-mail to access NCBI",
    )
    parser.add_argument(
        "--tool",
        choices=["curl", "wget"],
        default="curl",
        help="Downloader tool for prefetch fallback (default: curl)",
    )
    parser.add_argument(
        "--batch_size",
        type=int,
        default=1,
        help="Number of SRA accessions per batch (default: 1 to save SSD)",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=12,
        help="Number of CPU threads for parallel-fastq-dump (default: 12)",
    )
    parser.add_argument(
        "--max_spots",
        type=int,
        default=8000000,
        help="Maximum number of spots to download per SRA accession; 0 downloads all (default: 8000000)",
    )
    parser.add_argument(
        "--accession",
        type=str,
        default=None,
        help="Process only a specific SRA accession from the manifest",
    )
    parser.add_argument(
        "--mode",
        choices=["stream", "prefetch"],
        default="stream",
        help="Download mode: remote parallel streaming or full .sra prefetch (default: stream)",
    )
    parser.add_argument(
        "--exit_path",
        type=str,
        default="data",
        help="Base directory to save downloaded files (default: data)",
    )
    return parser.parse_args()


def read_manifest(manifest_path):
    with open(manifest_path, newline="", encoding="utf-8") as csvfile:
        return list(csv.DictReader(csvfile))


def fetch_single_genbank(acess, specie, email, exit_path):
    Entrez.email = email
    Entrez.tool = "mitogenome_analysis"
    os.makedirs(f"{exit_path}/genbank", exist_ok=True)
    gb_path = f"{exit_path}/genbank/{acess}.gb"

    if os.path.exists(gb_path):
        print(f"Accession {acess} already downloaded from GenBank. Skipping...")
        return gb_path, False

    print(f"Connecting to NCBI to download accession {acess} (expected species: {specie})...")
    try:
        with Entrez.efetch(db="nucleotide", id=acess, rettype="gb", retmode="text") as handle:
            record = SeqIO.read(handle, "genbank")
        organism = record.annotations.get("organism")
        if specie and organism != specie:
            print(f"Warning: Organism mismatch for {acess}: expected '{specie}', got '{organism}'.")
            sys.exit(1)
        SeqIO.write(record, gb_path, "genbank")
        SeqIO.write(record, f"{exit_path}/genbank/{organism}.fasta", "fasta")
        print(f"Download complete: {gb_path}\n")
        time.sleep(1)
        return gb_path, True
    except Exception as exc:
        print(f"Error processing GenBank accession {acess}: {exc}")
        sys.exit(1)


def download_from_ncbi(lines, email, exit_path):
    for line in lines:
        if line["source"].strip().lower() == "genbank":
            fetch_single_genbank(line["accession"].strip(), line["species"].strip(), email, exit_path)


def download_and_build_references(references_manifest, email, exit_path, rebuild=False):
    if not os.path.exists(references_manifest):
        print(f"Reference manifest not found ({references_manifest}). Skipping reference.gb build.")
        return

    ref_lines = read_manifest(references_manifest)
    ref_gb_paths = []
    any_downloaded = False

    for line in ref_lines:
        acess = line["accession"].strip()
        specie = line["species"].strip()
        gb_path, downloaded = fetch_single_genbank(acess, specie, email, exit_path)
        if gb_path and os.path.exists(gb_path):
            ref_gb_paths.append(gb_path)
        if downloaded:
            any_downloaded = True

    ref_dir = os.path.join(exit_path, "references")
    os.makedirs(ref_dir, exist_ok=True)
    combined_ref_path = os.path.join(ref_dir, "reference.gb")

    if not ref_gb_paths:
        print("Warning: No reference GenBank files available to build reference.gb.")
        return

    if os.path.exists(combined_ref_path) and not any_downloaded and not rebuild:
        print(f"Combined reference {combined_ref_path} already exists. Skipping rebuild.")
        return

    with open(combined_ref_path, "w", encoding="utf-8") as out_f:
        for gb_path in ref_gb_paths:
            with open(gb_path, "r", encoding="utf-8") as in_f:
                content = in_f.read().rstrip() + "\n"
                out_f.write(content)
    print(f"Combined {len(ref_gb_paths)} reference GenBank files into {combined_ref_path}\n")


def validate_sra(sra_path):
    subprocess.run(["vdb-validate", str(sra_path)], check=True)


def validate_paired_fastq_gz(directory, accession):
    r1 = Path(directory) / f"{accession}_1.fastq.gz"
    r2 = Path(directory) / f"{accession}_2.fastq.gz"
    if not r1.exists() or not r2.exists():
        raise RuntimeError(f"Missing paired FASTQ.GZ outputs in {directory} for {accession}")
    if r1.stat().st_size < 10240 or r2.stat().st_size < 10240:
        raise RuntimeError(
            f"FASTQ.GZ output unexpectedly small for {accession}: {r1.stat().st_size}, {r2.stat().st_size}"
        )
    subprocess.run(["gzip", "-t", str(r1), str(r2)], check=True)

    orphan = Path(directory) / f"{accession}.fastq.gz"
    if orphan.exists():
        orphan.unlink()


def run_parallel_fastq_dump(sra_target, out_dir, tmp_dir, threads, max_spots):
    command = [
        "parallel-fastq-dump",
        "--sra-id", str(sra_target),
        "--threads", str(threads),
        "--tmpdir", str(tmp_dir),
        "--split-3",
        "--gzip",
        "--outdir", str(out_dir),
    ]
    if max_spots and max_spots > 0:
        command.extend(["--minSpotId", "1", "--maxSpotId", str(max_spots)])
    print("Running:", " ".join(command))
    subprocess.run(command, check=True)


def download_via_prefetch(accession, sra_temp, threads, max_spots, tool):
    sra_path = Path(sra_temp) / f"{accession}.sra"
    url = subprocess.check_output(["srapath", accession]).decode("utf-8").strip()
    if tool == "curl":
        subprocess.run(["curl", "-f", "-C", "-", "-L", "-o", str(sra_path), url], check=True)
    else:
        subprocess.run(["wget", "-c", "-q", "-O", str(sra_path), url], check=True)
    validate_sra(sra_path)
    run_parallel_fastq_dump(sra_path, sra_temp, sra_temp, threads, max_spots)
    if sra_path.exists():
        sra_path.unlink()


def clean_dir(path):
    if os.path.exists(path):
        shutil.rmtree(path)
    os.makedirs(path, exist_ok=True)


def download_sra(lines, args):
    sra_lines = [l for l in lines if l["source"].strip().lower() == "sra"]
    if args.accession:
        sra_lines = [l for l in sra_lines if l["accession"].strip() == args.accession]
        if not sra_lines:
            raise ValueError(f"Accession {args.accession} not found as SRA in {args.manifest}")

    for i in range(0, len(sra_lines), args.batch_size):
        batch = sra_lines[i : i + args.batch_size]
        print(f"\n--- Starting SRA Batch {i // args.batch_size + 1} ---")
        for line in batch:
            accession = line["accession"].strip()
            specie = line["species"].strip()

            sra_temp = f"{args.exit_path}/sra/{specie}_temp"
            sra_final = f"{args.exit_path}/sra/{specie}"

            existing_r1 = Path(sra_final) / f"{accession}_1.fastq.gz"
            existing_r2 = Path(sra_final) / f"{accession}_2.fastq.gz"
            if existing_r1.exists() and existing_r2.exists():
                print(f"Paired FASTQ.GZ for {accession} already exists in {sra_final}. Skipping...")
                continue

            clean_dir(sra_temp)
            success = False

            if args.mode == "stream":
                for attempt_threads in ([args.threads, min(args.threads, 6)] if args.threads > 6 else [args.threads]):
                    try:
                        run_parallel_fastq_dump(accession, sra_temp, sra_temp, attempt_threads, args.max_spots)
                        validate_paired_fastq_gz(sra_temp, accession)
                        success = True
                        break
                    except (CalledProcessError, RuntimeError) as exc:
                        print(f"Stream attempt with {attempt_threads} threads failed for {accession}: {exc}")
                        clean_dir(sra_temp)

            if not success:
                print(f"Falling back to prefetch mode for {accession}...")
                try:
                    clean_dir(sra_temp)
                    download_via_prefetch(accession, sra_temp, args.threads, args.max_spots, args.tool)
                    validate_paired_fastq_gz(sra_temp, accession)
                    success = True
                except (CalledProcessError, RuntimeError) as exc:
                    print(f"Error in {accession} SRA download/conversion (incomplete files in {sra_temp}): {exc}")
                    sys.exit(1)

            if os.path.exists(sra_final):
                shutil.rmtree(sra_final)
            os.rename(sra_temp, sra_final)
            print(f"Download and gzip conversion complete for {accession}, stored in {sra_final}\n")

    print("All requested SRA downloads and conversions completed successfully.")


def main():
    args = parse_args()
    lines = read_manifest(args.manifest)
    download_from_ncbi(lines, args.email, args.exit_path)
    download_and_build_references(args.references, args.email, args.exit_path, rebuild=args.rebuild_references)
    download_sra(lines, args)


if __name__ == "__main__":
    main()
