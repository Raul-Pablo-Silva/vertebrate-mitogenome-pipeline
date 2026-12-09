import os
import subprocess
import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

parser = argparse.ArgumentParser(
    description="Standardizes mitogenomes to start at tRNA-Phe on the positive strand"
)

parser.add_argument(
    "-r",
    "--reference",
    type=str,
    default="data/references/reference.gb",
    help="Path to the reference GenBank file (default: data/references/reference.gb)",
)

parser.add_argument(
    "-i",
    "--input_dir",
    type=str,
    default="results/04_assembly/assembled",
    help="Directory containing assembled mitogenome FASTA files (default: results/04_assembly/assembled)",
)

parser.add_argument(
    "-o",
    "--output_dir",
    type=str,
    default="results/05_standardize",
    help="Output directory for standardized FASTA files and logs (default: results/05_standardize)",
)

parser.add_argument(
    "-q",
    "--query_fasta",
    type=str,
    default="data/trnF/trnF_ref.fasta",
    help="Path to save the extracted tRNA-Phe query FASTA (default: data/trnF/trnF_ref.fasta)",
)

args = parser.parse_args()

def extract_trnf_from_gb(gb_path, query_fasta_path):
    os.makedirs(os.path.dirname(query_fasta_path), exist_ok=True)
    trnf_records = []

    for record in SeqIO.parse(gb_path, "genbank"):
        organism = record.annotations.get("organism", record.id).replace(" ", "_")

        for feature in record.features:
            if feature.type != "tRNA":
                continue

            products = feature.qualifiers.get("product", [])
            genes = feature.qualifiers.get("gene", [])

            is_trnf = any("trna-phe" in p.lower() for p in products) or any(
                "trnf" in g.lower() for g in genes
            )

            if is_trnf:
                trnf_seq = feature.extract(record.seq)
                trnf_id = f"{organism}_trnF"
                trnf_rec = SeqRecord(trnf_seq, id=trnf_id, description="")
                trnf_records.append(trnf_rec)
                break

    if not trnf_records:
        raise ValueError(f"No tRNA-Phe features found in {gb_path}")

    SeqIO.write(trnf_records, query_fasta_path, "fasta")
    print(f"[Block 1] Extracted {len(trnf_records)} tRNA-Phe sequences to {query_fasta_path}")



def run_blastn(query_fasta, subject_fasta, blast_out_path):
    command = [
        "blastn",
        "-task", "blastn",
        "-query", query_fasta,
        "-subject", subject_fasta,
        "-outfmt", "6",
        "-out", blast_out_path,
    ]
    subprocess.run(command, check=True)


def parse_best_blast_hit(blast_out_path):
    best_hit = None
    best_bitscore = -1.0

    with open(blast_out_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            qseqid = cols[0]
            pident = float(cols[2])
            length = int(cols[3])
            qstart = int(cols[6])
            qend = int(cols[7])
            sstart = int(cols[8])
            send = int(cols[9])
            evalue = float(cols[10])
            bitscore = float(cols[11])

            if bitscore > best_bitscore:
                best_bitscore = bitscore
                best_hit = {
                    "qseqid": qseqid,
                    "pident": pident,
                    "length": length,
                    "qstart": qstart,
                    "qend": qend,
                    "sstart": sstart,
                    "send": send,
                    "evalue": evalue,
                    "bitscore": bitscore,
                }

    if best_hit is None:
        raise ValueError(f"No BLAST hits found in {blast_out_path}")

    if best_hit["sstart"] < best_hit["send"]:
        best_hit["strand"] = "+"
        best_hit["adjusted_start_1based"] = best_hit["sstart"] - (best_hit["qstart"] - 1)
    else:
        best_hit["strand"] = "-"
        best_hit["adjusted_start_1based"] = best_hit["sstart"] + (best_hit["qstart"] - 1)

    return best_hit

def standardize_and_save(subject_fasta, best_hit, output_fasta_path):
    record = SeqIO.read(subject_fasta, "fasta")
    seq = record.seq
    seq_len = len(seq)

    strand = best_hit["strand"]
    adj_start_1based = best_hit["adjusted_start_1based"]

    if strand == "+":
        start_index_0based = (adj_start_1based - 1) % seq_len
    else:
        seq = seq.reverse_complement()
        start_index_0based = (seq_len - adj_start_1based) % seq_len

    rotated_seq = seq[start_index_0based:] + seq[:start_index_0based]

    filename = os.path.basename(subject_fasta)
    header_id = os.path.splitext(filename)[0]

    new_record = SeqRecord(rotated_seq, id=header_id, description="")
    SeqIO.write(new_record, output_fasta_path, "fasta")

    return seq_len, start_index_0based + 1


def main():
    standardized_dir = os.path.join(args.output_dir, "standardized")
    logs_dir = os.path.join(args.output_dir, "logs")
    os.makedirs(standardized_dir, exist_ok=True)
    os.makedirs(logs_dir, exist_ok=True)


    extract_trnf_from_gb(args.reference, args.query_fasta)

    fasta_files = sorted(
        f for f in os.listdir(args.input_dir) if f.endswith(".fasta")
    )

    if not fasta_files:
        raise FileNotFoundError(f"No .fasta files found in {args.input_dir}")

    summary_path = os.path.join(logs_dir, "summary_report.tsv")
    with open(summary_path, "w", encoding="utf-8") as report:
        report.write(
            "file\tlength_bp\tbest_ref_query\tbitscore\tpident\toriginal_strand\t"
            "blast_sstart\tblast_qstart\tadjusted_start_1based\trotation_cut_pos_1based\tnew_start\n"
        )

        for fasta_file in fasta_files:
            subject_path = os.path.join(args.input_dir, fasta_file)
            species_prefix = os.path.splitext(fasta_file)[0]
            blast_out_path = os.path.join(logs_dir, f"{species_prefix}_blast.tsv")
            output_fasta_path = os.path.join(standardized_dir, fasta_file)

            print(f"\n>>> Processing {fasta_file}...")

            run_blastn(args.query_fasta, subject_path, blast_out_path)

            best_hit = parse_best_blast_hit(blast_out_path)

   
            seq_len, cut_pos_1based = standardize_and_save(
                subject_path, best_hit, output_fasta_path
            )

            print(
                f"    Best hit: {best_hit['qseqid']} (bitscore={best_hit['bitscore']}, "
                f"strand={best_hit['strand']}, original_start={best_hit['sstart']}, "
                f"qstart={best_hit['qstart']})"
            )
            print(f"    Saved standardized FASTA to: {output_fasta_path}")

            report.write(
                f"{fasta_file}\t{seq_len}\t{best_hit['qseqid']}\t{best_hit['bitscore']}\t"
                f"{best_hit['pident']}\t{best_hit['strand']}\t{best_hit['sstart']}\t"
                f"{best_hit['qstart']}\t{best_hit['adjusted_start_1based']}\t"
                f"{cut_pos_1based}\t1\n"
            )

    print(f"\n[Done] Summary report saved to {summary_path}")


if __name__ == "__main__":
    main()
