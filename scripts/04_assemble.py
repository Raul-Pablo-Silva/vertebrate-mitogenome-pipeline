import subprocess
import csv
import argparse
import os
import shutil

parser = argparse.ArgumentParser(
    description="Assemble mitogenomes from cleaned paired reads using GetOrganelle."
)
parser.add_argument(
    "-m",
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Manifest CSV path (default: manifest/sampling.csv)",
)
parser.add_argument(
    "-o",
    "--output_dir",
    type=str,
    default="results/04_assembly",
    help="Output directory for GetOrganelle assemblies (default: results/04_assembly)",
)
parser.add_argument(
    "-t",
    "--threads",
    type=int,
    default=4,
    help="Number of threads for GetOrganelle (default: 4)",
)
parser.add_argument(
    "-F",
    "--organelle_type",
    type=str,
    default="animal_mt",
    help="Target organelle type: animal_mt, embplant_mt, fungus_mt, embplant_pt (default: animal_mt)",
)
parser.add_argument(
    "-i",
    "--input_dir",
    type=str,
    default="results/03_clean_reads",
    help="Directory containing cleaned FASTQ files (default: results/03_clean_reads)",
)
parser.add_argument(
    "--assembled_dir",
    type=str,
    default="results/04_assembly/assembled",
    help="Directory to collect standardized-name assembled mitogenomes for step 05 (default: results/04_assembly/assembled)",
)
parser.add_argument(
    "-k",
    "--kmers",
    type=str,
    default="21,45,65,85,105",
    help="K-mer values separated by comma (default: 21,45,65,85,105)",
)

args = parser.parse_args()


def read_manifest(manifest):
    with open(manifest, newline="", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)
        return list(reader)


def find_fastq_files(lines, input_dir):
    fastq_files = {}
    for line in lines:
        specie = line["species"].strip()
        source = line["source"].strip()
        accession = line["accession"].strip()
        if source.lower() != "sra":
            continue
        path = os.path.join(input_dir, specie)
        r1 = os.path.join(path, f"{accession}_cleaned_1.fastq.gz")
        r2 = os.path.join(path, f"{accession}_cleaned_2.fastq.gz")
        if os.path.exists(r1) and os.path.exists(r2):
            if specie not in fastq_files:
                fastq_files[specie] = []
            fastq_files[specie].append((r1, r2))
        else:
            raise FileNotFoundError(f"Cleaned FASTQ.GZ files do not exist for {specie}: {r1} or {r2}")
    return fastq_files


def build_getorganelle_command(r1, r2, output_dir, organelle_type, threads, kmers):
    return [
        "get_organelle_from_reads.py",
        "-1", r1,
        "-2", r2,
        "-o", output_dir,
        "-F", organelle_type,
        "-t", str(threads),
        "-k", kmers,
        "--overwrite",
    ]


def run_getorganelle(command):
    subprocess.run(command, check=True)


def check_and_collect_output_files(output_dir, assembled_dir, fastq_files):
    os.makedirs(assembled_dir, exist_ok=True)
    for specie in fastq_files.keys():
        path = os.path.join(output_dir, specie)
        complete_fastas = []
        partial_fastas = []
        for root, _, files in os.walk(path):
            for file in sorted(files):
                full_path = os.path.join(root, file)
                if file.endswith(".fasta") and os.path.getsize(full_path) > 0:
                    if "complete" in file:
                        print(f"[Success - Complete] {specie}: {file}")
                        complete_fastas.append(full_path)
                    elif "path_sequence" in file:
                        print(f"[Success - Partial] {specie}: {file}")
                        partial_fastas.append(full_path)

        candidates = complete_fastas if complete_fastas else partial_fastas
        if not candidates:
            print(f"[Warning] FASTA for {specie} not found in {path}")
            continue

        selected = candidates[0]
        dest_name = f"{specie.replace(' ', '_')}_mitogenome.fasta"
        dest_path = os.path.join(assembled_dir, dest_name)
        shutil.copy2(selected, dest_path)
        print(f"    -> Copied {os.path.basename(selected)} to {dest_path}")
        if len(candidates) > 1:
            print(
                f"    [Note] {specie} produced {len(candidates)} candidate FASTAs; "
                f"copied the first one ({os.path.basename(selected)}). Review if needed."
            )


def main():
    os.makedirs(args.output_dir, exist_ok=True)
    lines = read_manifest(args.manifest)
    fastq_dict = find_fastq_files(lines, args.input_dir)

    for specie, files in fastq_dict.items():
        specie_dir = os.path.join(args.output_dir, specie)
        os.makedirs(specie_dir, exist_ok=True)
        for r1, r2 in files:
            print(f"\n>>> Starting GetOrganelle assembly for {specie}...")
            command = build_getorganelle_command(
                r1, r2, specie_dir, args.organelle_type, args.threads, args.kmers
            )
            run_getorganelle(command)

    print("\n>>> Checking and collecting output files...")
    check_and_collect_output_files(args.output_dir, args.assembled_dir, fastq_dict)


if __name__ == "__main__":
    main()
