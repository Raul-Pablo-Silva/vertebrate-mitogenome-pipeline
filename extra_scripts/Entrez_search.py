import csv 
import os
from Bio import Entrez
import argparse
from Bio import SeqIO
import xml.etree.ElementTree as ET
import time
import json
parser = argparse.ArgumentParser(
    description="Reads a CSV file containing a list of genera and families and returns all mitogenome accessions in GenBank or whole-genome reads in SRA"
)

parser.add_argument(
    "-m",
    "--manifest",
    type=str,
    default="manifest/genus_list.csv"
)

parser.add_argument(
    "--email",
    "-e",
    type=str
)
parser.add_argument(
    "--output_folder",
    "-o",
    type=str,
    default="manifest/sampling.csv"
)
parser.add_argument(
    "--ncbi_key",
    "-k",
    type=str,
    default=None
)
args = parser.parse_args()
if args.ncbi_key:
    Entrez.api_key = args.ncbi_key
Entrez.email = args.email 
def read_csv(manifest):
    with open(manifest, encoding="utf-8", newline="") as csvfile:
        reader = csv.DictReader(csvfile)
        lines = list(reader)
        return lines

def enter_genbank(lines):
    for_specie = {
    
}
    no_ids = []
    for line in lines:
        time.sleep(0.25)
        genus = line["genus"].strip()
        print(f"Searching for {genus} in GenBank...")
        term_gb = (
            f'{genus}[Organism] '
            'AND mitochondrion[Filter] '
            'AND "Complete genome"[Title] '
            'AND 14000:25000[SLEN]'
        )
        handle = Entrez.esearch(db="nuccore", term=term_gb, retmax=100)
        results = Entrez.read(handle)
        ids = results["IdList"]
        if not ids:
            no_ids.append(genus)
            print(f"{genus} mitogenome not found in GenBank")
            continue
        else:
            handle2 = Entrez.esummary(db="nuccore", id=",".join(ids), retmode="json")
            data = json.load(handle2)
            handle2.close()

            for uid in ids:
                doc = data["result"][uid]
                accession = doc["accessionversion"]
                specie = doc["organism"]
                if specie in for_specie:
                    continue
                entry = {
                    "group":"ingroup",
                    "genus":genus,
                    "species":specie,
                    "source":"genbank",
                    "accession":accession
                }
                for_specie[specie] = entry
                print(f"Found {genus} mitogenome in GenBank\n  accession: {accession}\n  species: {specie}")
    return for_specie, no_ids

def enter_sra(lines, for_specie):
    for line in lines:
            time.sleep(0.25)
            genus = line["genus"].strip()
            print(f"Searching for {genus} reads in SRA...")
            term_sra = (
                f'"{genus}"[Organism] '
                'AND "WGS"[Strategy] ' 
                'AND "ILLUMINA" [Platform] '
                'AND "PAIRED"[Layout] '
            )
            handle = Entrez.esearch(db="sra", term=term_sra, retmax=100)
            results = Entrez.read(handle)
            ids = results["IdList"]
            if not ids:
                print(f"{genus} not found in SRA")
                continue
            handle2 = Entrez.efetch(db="sra", id=ids, retmode="xml")
            root = ET.fromstring(handle2.read())
            for pkg in root.findall("EXPERIMENT_PACKAGE"):
                specie = pkg.findtext(".//SAMPLE_NAME/SCIENTIFIC_NAME")
                run = pkg.find(".//RUN")
                if run is not None:
                    srr = run.attrib.get("accession")
                else:
                    continue
                if specie in for_specie:
                    continue
                else:
                    entry = {
                        "group":"ingroup",
                        "genus":genus,
                        "species":specie,
                        "source":"sra",
                        "accession":srr
                    }
                    print(f"Found {genus} whole-genome reads in SRA\n  accession: {srr}\n  species: {specie}")
                    for_specie[specie] = entry
    return for_specie

def save_csv(for_specie, out):
    collums = ["group", "genus", "species", "source", "accession"]
    with open(out, "w", newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=collums)
        writer.writeheader()
        writer.writerows(for_specie.values())

def main():
    lines = read_csv(args.manifest)
    for_specie, no_id = enter_genbank(lines)
    for_specie2 = enter_sra(lines, for_specie)
    save_csv(for_specie2, args.output_folder)
if __name__ == "__main__":
    main()









