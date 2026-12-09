import os
import subprocess
import argparse
import csv
from Bio import SeqIO

parser = argparse.ArgumentParser(
    description="Performs phylogenetic reconstruction and ancestral sequence inference using MAFFT and IQ-TREE 3 from annotated GenBank (.gb) files"
)
parser.add_argument(
    "-p",
    "--path",
    type=str,
    default="results/07_dloop",
    help="Directory containing annotated GenBank (.gb) files for all species (default: results/07_dloop)",
)
parser.add_argument(
    "-t",
    "--threads",
    type=str,
    default="8",
    help="Number of CPU threads for MAFFT and IQ-TREE (default: 8)",
)
parser.add_argument(
    "-o",
    "--out",
    type=str,
    default="results/08_phylogeny",
    help="Output directory for phylogeny files (default: results/08_phylogeny)",
)
parser.add_argument(
    "-m",
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Path to the sampling manifest CSV (default: manifest/sampling.csv)",
)
parser.add_argument(
    "--outgroup",
    type=str,
    default=None,
    help="Outgroup taxon name(s) separated by comma (default: auto-detected from group=outgroup in manifest)",
)
parser.add_argument(
    "--include_nd6",
    action="store_true",
    help="Include ND6 (L-strand PCG) in addition to the 14 default genes (13 PCGs + 2 rRNAs)",
)
args = parser.parse_args()

BASE_GENES = [
    "ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3",
    "ND3", "ND4", "ND4L", "ND5", "CYTB", "rrnS", "rrnL",
]

GENE_ALIASES = {
    "nd1": "ND1", "nad1": "ND1",
    "nd2": "ND2", "nad2": "ND2",
    "cox1": "COX1", "co1": "COX1", "coi": "COX1",
    "cox2": "COX2", "co2": "COX2", "coii": "COX2",
    "atp8": "ATP8", "atpase8": "ATP8",
    "atp6": "ATP6", "atpase6": "ATP6",
    "cox3": "COX3", "co3": "COX3", "coiii": "COX3",
    "nd3": "ND3", "nad3": "ND3",
    "nd4": "ND4", "nad4": "ND4",
    "nd4l": "ND4L", "nad4l": "ND4L",
    "nd5": "ND5", "nad5": "ND5",
    "nd6": "ND6", "nad6": "ND6",
    "cytb": "CYTB", "cob": "CYTB", "cytochrome b": "CYTB",
    "rrns": "rrnS", "s-rrna": "rrnS", "12s ribosomal rna": "rrnS", "12s rrna": "rrnS",
    "rrnl": "rrnL", "l-rrna": "rrnL", "16s ribosomal rna": "rrnL", "16s rrna": "rrnL",
}


def read_manifest(manifest):
    species = []
    outgroups = []
    with open(manifest, newline="", encoding="utf-8") as csvfile:
        reader = csv.DictReader(csvfile)
        for line in reader:
            sp = line["species"].strip().replace(" ", "_")
            species.append(sp)
            if line.get("group", "").strip().lower() == "outgroup":
                outgroups.append(sp)
    return species, outgroups


def normalize_gene_name(feature):
    if feature.type not in ("CDS", "rRNA"):
        return None

    candidates = []
    for key in ("gene", "product"):
        for val in feature.qualifiers.get(key, []):
            candidates.append(val.strip().lower())

    for cand in candidates:
        if cand in GENE_ALIASES:
            return GENE_ALIASES[cand]

    if feature.type == "rRNA":
        joined = " ".join(candidates)
        if "12s" in joined or "small subunit" in joined:
            return "rrnS"
        if "16s" in joined or "large subunit" in joined:
            return "rrnL"

    return None


def extract_species_genes(gb_path, genes_set):
    record = SeqIO.read(gb_path, "genbank")
    extracted = {}
    for feature in record.features:
        gene_name = normalize_gene_name(feature)
        if gene_name in genes_set and gene_name not in extracted:
            extracted[gene_name] = str(feature.extract(record.seq))
    return extracted


def create_genes_fasta(species_list, base_path, genes_list, out_dir):
    genes_dir = os.path.join(out_dir, "genes_fasta")
    os.makedirs(genes_dir, exist_ok=True)
    genes_set = set(genes_list)

    species_genes = {}
    for specie in species_list:
        gb_path = os.path.join(base_path, f"{specie}.gb")
        if not os.path.exists(gb_path):
            raise FileNotFoundError(
                f"GenBank file not found for {specie}: {gb_path}. "
                f"Run scripts/07_annotate_dloop.py first so all species from {args.manifest} are in {base_path}."
            )
        extracted = extract_species_genes(gb_path, genes_set)
        missing = [g for g in genes_list if g not in extracted]
        if missing:
            print(f"[Warning] {specie} missing gene(s): {', '.join(missing)}")
        else:
            print(f"[Extract] {specie}: {len(extracted)}/{len(genes_list)} genes extracted from {gb_path}")
        species_genes[specie] = extracted

    for gene in genes_list:
        out_fasta = os.path.join(genes_dir, f"{gene}.fasta")
        count = 0
        with open(out_fasta, "w", encoding="utf-8") as handle:
            for specie in species_list:
                seq = species_genes[specie].get(gene)
                if seq:
                    handle.write(f">{specie}@{gene}\n{seq}\n")
                    count += 1
        if count == 0:
            raise ValueError(f"No sequences extracted for gene {gene} across species in {base_path}")


def run_mafft(genes_list, out_dir, threads):
    mafft_dir = os.path.join(out_dir, "mafft")
    os.makedirs(mafft_dir, exist_ok=True)
    for gene in genes_list:
        input_fasta = os.path.join(out_dir, "genes_fasta", f"{gene}.fasta")
        output_fasta = os.path.join(mafft_dir, f"{gene}_aligned.fasta")
        cmd = ["mafft", "--auto", "--thread", str(threads), input_fasta]
        with open(output_fasta, "w", encoding="utf-8") as out_f:
            subprocess.run(cmd, stdout=out_f, check=True)


def create_unified_fasta(genes_list, out_dir, species_list):
    unified_dir = os.path.join(out_dir, "unified_fasta")
    os.makedirs(unified_dir, exist_ok=True)

    aligned_by_gene = {}
    gene_lengths = {}
    for gene in genes_list:
        aligned_fasta = os.path.join(out_dir, "mafft", f"{gene}_aligned.fasta")
        seqs = {}
        for rec in SeqIO.parse(aligned_fasta, "fasta"):
            sp_name = rec.id.split("@")[0]
            seqs[sp_name] = str(rec.seq)
        if not seqs:
            raise ValueError(f"Empty alignment file: {aligned_fasta}")
        gene_len = len(next(iter(seqs.values())))
        aligned_by_gene[gene] = seqs
        gene_lengths[gene] = gene_len

    unified_path = os.path.join(unified_dir, "unified.fasta")
    total_len = sum(gene_lengths.values())
    with open(unified_path, "w", encoding="utf-8") as unified_file:
        for specie in species_list:
            parts = []
            for gene in genes_list:
                seq = aligned_by_gene[gene].get(specie)
                if seq is None:
                    seq = "-" * gene_lengths[gene]
                parts.append(seq)
            full_seq = "".join(parts)
            unified_file.write(f">{specie}\n{full_seq}\n")

    print(f"[Concat] Wrote {len(species_list)} species ({total_len} bp) to {unified_path}")


def create_nex_file(genes_list, out_dir):
    partitions_path = os.path.join(out_dir, "unified_fasta", "partitions.nex")
    with open(partitions_path, "w", encoding="utf-8") as partitions_nex:
        partitions_nex.write("#nexus\nbegin sets;\n")
        pos = 1
        for gene in genes_list:
            aligned_fasta = os.path.join(out_dir, "mafft", f"{gene}_aligned.fasta")
            first = next(SeqIO.parse(aligned_fasta, "fasta"))
            size = len(first.seq)
            end = size + pos - 1
            partitions_nex.write(f"charset {gene} = {pos}-{end};\n")
            pos += size
        partitions_nex.write("end;\n")
    print(f"[Partitions] Wrote {len(genes_list)} partitions to {partitions_path}")


def run_iq_tree(out_dir, threads, outgroup=None):
    fasta_path = os.path.join(out_dir, "unified_fasta", "unified.fasta")
    partitions_path = os.path.join(out_dir, "unified_fasta", "partitions.nex")
    iqtree_dir = os.path.join(out_dir, "IQtree")
    os.makedirs(iqtree_dir, exist_ok=True)

    iq_tree_command = [
        "iqtree3",
        "-s", fasta_path,
        "-p", partitions_path,
        "-m", "MFP",
        "-B", "1000",
        "-alrt", "1000",
        "--ancestral",
        "-T", str(threads),
        "--prefix", os.path.join(iqtree_dir, "IQtree"),
        "-redo",
    ]
    if outgroup:
        iq_tree_command.extend(["-o", outgroup])

    print(f"[IQ-TREE] Running: {' '.join(iq_tree_command)}")
    subprocess.run(iq_tree_command, check=True)


def main():
    os.makedirs(args.out, exist_ok=True)
    genes_list = list(BASE_GENES)
    if args.include_nd6:
        genes_list.insert(genes_list.index("CYTB"), "ND6")

    species_list, manifest_outgroups = read_manifest(args.manifest)
    outgroup = args.outgroup if args.outgroup else (",".join(manifest_outgroups) if manifest_outgroups else None)

    print(f"[Init] Species ({len(species_list)}): {', '.join(species_list)}")
    print(f"[Init] Outgroup: {outgroup if outgroup else 'None (unrooted)'}")
    print(f"[Init] Genes ({len(genes_list)}): {', '.join(genes_list)}")

    create_genes_fasta(species_list, args.path, genes_list, args.out)
    run_mafft(genes_list, args.out, args.threads)
    create_unified_fasta(genes_list, args.out, species_list)
    create_nex_file(genes_list, args.out)
    run_iq_tree(args.out, args.threads, outgroup=outgroup)


if __name__ == "__main__":
    main()
