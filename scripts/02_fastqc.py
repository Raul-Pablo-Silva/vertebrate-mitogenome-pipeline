import subprocess
import sys
import csv
import argparse
import os
import re

parser = argparse.ArgumentParser(description="Run FastQC quality control on paired SRA FASTQ files.")
parser.add_argument(
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Path to the CSV manifest file (default: manifest/sampling.csv)",
)
parser.add_argument(
    "--output_dir",
    type=str,
    default="results/02_fastqc",
    help="Path to the output directory (default: results/02_fastqc)",
)
parser.add_argument(
    "--threads",
    type=int,
    default=4,
    help="Number of threads to use (default: 4)",
)
parser.add_argument(
    "--fastq_dir",
    type=str,
    default="data/sra",
    help="Path to the directory containing FASTQ files (default: data/sra)",
)

args = parser.parse_args()
manifest = args.manifest
output_dir = args.output_dir
threads = args.threads
fastq_dir = args.fastq_dir


def read_manifest(manifest_path):
    with open(manifest_path, "r", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)
        return list(reader)


def find_species(manifest_lines):
    species_list = []
    for line in manifest_lines:
        if line["source"].strip().upper() == "SRA":
            species_list.append(line["species"].strip())
    return list(set(species_list))


def find_fastq_files(manifest_lines):
    fastq_files = {}
    for line in manifest_lines:
        if line["source"].strip().upper() != "SRA":
            continue
        species = line["species"].strip()
        accession = line["accession"].strip()
        path = os.path.join(fastq_dir, species)
        r1_gz = os.path.join(path, f"{accession}_1.fastq.gz")
        r2_gz = os.path.join(path, f"{accession}_2.fastq.gz")
        r1_plain = os.path.join(path, f"{accession}_1.fastq")
        r2_plain = os.path.join(path, f"{accession}_2.fastq")
        if os.path.exists(r1_gz) and os.path.exists(r2_gz):
            r1, r2 = r1_gz, r2_gz
        elif os.path.exists(r1_plain) and os.path.exists(r2_plain):
            r1, r2 = r1_plain, r2_plain
        else:
            print(f"Warning: FASTQ files for {accession} not found in {path}. Skipping.")
            continue

        if species not in fastq_files:
            fastq_files[species] = []
        fastq_files[species].append((r1, r2))
    return fastq_files


def build_fastqc_command(r1, r2, out_dir, num_threads):
    return [
        "fastqc",
        "--outdir", out_dir,
        "-t", str(num_threads),
        r1,
        r2,
    ]


def run_fastqc(command):
    try:
        subprocess.run(command, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error: FastQC command failed with exit code {e.returncode}.")
        sys.exit(1)


def create_species_directories(species_list, out_dir):
    for species in species_list:
        species_dir = os.path.join(out_dir, species)
        os.makedirs(species_dir, exist_ok=True)


def main():
    os.makedirs(output_dir, exist_ok=True)
    lines = read_manifest(manifest)

    species_list = find_species(lines)
    create_species_directories(species_list, output_dir)

    fastq_files = find_fastq_files(lines)

    for species, files in fastq_files.items():
        species_dir = os.path.join(output_dir, species)

        for r1, r2 in files:
            r1_fastqc = os.path.join(species_dir, re.sub(r"\.fastq(\.gz)?$", "_fastqc.html", os.path.basename(r1)))
            r2_fastqc = os.path.join(species_dir, re.sub(r"\.fastq(\.gz)?$", "_fastqc.html", os.path.basename(r2)))

            if os.path.exists(r1_fastqc) and os.path.exists(r2_fastqc):
                print(f"FastQC report for {r1} and {r2} already exists in {species_dir}. Skipping.")
                continue

            command = build_fastqc_command(r1, r2, species_dir, threads)
            print(f"Running FastQC for {r1} and {r2}, saving in {species_dir}...")
            run_fastqc(command)


if __name__ == "__main__":
    main()
