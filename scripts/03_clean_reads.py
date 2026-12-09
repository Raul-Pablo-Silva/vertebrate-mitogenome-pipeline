import subprocess
import csv
import argparse
import os
import re

parser = argparse.ArgumentParser(description="Filter and trim paired-end FASTQ reads using fastp.")
parser.add_argument(
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Manifest path (default: manifest/sampling.csv)",
)
parser.add_argument(
    "--output_dir",
    type=str,
    default="results/03_clean_reads",
    help="Directory to save processed reads (default: results/03_clean_reads)",
)
parser.add_argument(
    "--threads",
    type=int,
    default=4,
    help="Number of threads to use for fastp (default: 4)",
)
parser.add_argument(
    "--min_length",
    type=int,
    default=50,
    help="Minimum length of reads to keep (default: 50)",
)
parser.add_argument(
    "--quality_threshold",
    type=int,
    default=20,
    help="Quality threshold for filtering reads (default: 20)",
)
parser.add_argument(
    "--fastq_path",
    type=str,
    default="data/sra",
    help="Path to the raw SRA FASTQ files (default: data/sra)",
)

args = parser.parse_args()


def read_manifest(manifest):
    with open(manifest, newline="", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)
        return list(reader)


def find_fastq_files(lines, fastq_path):
    fastq_files = {}
    for line in lines:
        if line["source"].strip().upper() != "SRA":
            continue
        species = line["species"].strip()
        accession = line["accession"].strip()
        path = os.path.join(fastq_path, species)
        r1_gz = os.path.join(path, f"{accession}_1.fastq.gz")
        r2_gz = os.path.join(path, f"{accession}_2.fastq.gz")
        r1_plain = os.path.join(path, f"{accession}_1.fastq")
        r2_plain = os.path.join(path, f"{accession}_2.fastq")

        if os.path.exists(r1_gz) and os.path.exists(r2_gz):
            r1, r2 = r1_gz, r2_gz
        elif os.path.exists(r1_plain) and os.path.exists(r2_plain):
            r1, r2 = r1_plain, r2_plain
        else:
            raise FileNotFoundError(f"FASTQ files not found for {accession}: {r1_gz} / {r1_plain}")

        if species not in fastq_files:
            fastq_files[species] = []
        fastq_files[species].append((r1, r2))

    return fastq_files


def build_fastp_command(r1, r2, species_dir, threads, min_length, quality_threshold):
    base_name = re.sub(r"_1\.fastq(\.gz)?$", "", os.path.basename(r1))
    output_r1 = os.path.join(species_dir, f"{base_name}_cleaned_1.fastq.gz")
    output_r2 = os.path.join(species_dir, f"{base_name}_cleaned_2.fastq.gz")
    return [
        "fastp",
        "-i", r1,
        "-I", r2,
        "-o", output_r1,
        "-O", output_r2,
        "--detect_adapter_for_pe",
        "--html", os.path.join(species_dir, f"{base_name}_fastp_report.html"),
        "--json", os.path.join(species_dir, f"{base_name}_fastp_report.json"),
        "--dont_overwrite",
        "--thread", str(threads),
        "--length_required", str(min_length),
        "--qualified_quality_phred", str(quality_threshold),
    ]


def run_fastp(command):
    subprocess.run(command, check=True)


def check_output_files(output_dir):
    for root, _, files in os.walk(output_dir):
        for file in files:
            if file.endswith("_cleaned_1.fastq.gz") or file.endswith("_cleaned_2.fastq.gz"):
                print(f"Output file created: {os.path.join(root, file)}")


def main():
    os.makedirs(args.output_dir, exist_ok=True)
    lines = read_manifest(args.manifest)
    fastq_dict = find_fastq_files(lines, args.fastq_path)

    for species, files in fastq_dict.items():
        species_dir = os.path.join(args.output_dir, species)
        os.makedirs(species_dir, exist_ok=True)

        for r1, r2 in files:
            command = build_fastp_command(
                r1, r2, species_dir, args.threads, args.min_length, args.quality_threshold
            )
            print(f"Running fastp for {r1} and {r2}, saving in {species_dir}...")
            run_fastp(command)

    check_output_files(args.output_dir)


if __name__ == "__main__":
    main()
