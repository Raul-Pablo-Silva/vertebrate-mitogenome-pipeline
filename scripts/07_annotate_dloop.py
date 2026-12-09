import os
import csv
import subprocess
import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

parser = argparse.ArgumentParser(
    description="Extracts reference D-loops, detects CR1/CR2/CR3 via BLAST + flanking gene boundaries, and adds D-loop features to GenBank files"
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
    default="results/06_annotation",
    help="Directory containing MitoFinder output folders with .gb files (default: results/06_annotation)",
)

parser.add_argument(
    "-o",
    "--output_dir",
    type=str,
    default="results/07_dloop",
    help="Directory to save final GenBank (.gb) files ready for OGDRAW/visualization (default: results/07_dloop)",
)

parser.add_argument(
    "-q",
    "--query_fasta",
    type=str,
    default="data/d_loop_ref/dloop_ref.fasta",
    help="Path to save the extracted reference D-loop FASTA (default: data/d_loop_ref/dloop_ref.fasta)",
)

parser.add_argument(
    "-m",
    "--min_hit_length",
    type=int,
    default=100,
    help="Minimum BLAST alignment length (bp) to confirm a Control Region (default: 100)",
)

parser.add_argument(
    "-l",
    "--log_dir",
    type=str,
    default="results/07_dloop/logs",
    help="Directory to save BLAST tables and summary report (default: results/07_dloop/logs)",
)

parser.add_argument(
    "--manifest",
    type=str,
    default="manifest/sampling.csv",
    help="Manifest CSV path to also include GenBank species in 07_dloop (default: manifest/sampling.csv)",
)

parser.add_argument(
    "--genbank_dir",
    type=str,
    default="data/genbank",
    help="Directory containing downloaded GenBank (.gb) files (default: data/genbank)",
)

args = parser.parse_args()

def extract_dloops_from_gb(gb_path, query_fasta_path):
    os.makedirs(os.path.dirname(query_fasta_path), exist_ok=True)
    dloop_records = []

    for record in SeqIO.parse(gb_path, "genbank"):
        organism = record.annotations.get("organism", record.id).replace(" ", "_")
        cr_index = 1

        for feature in record.features:
            notes = " ".join(feature.qualifiers.get("note", [])).lower()
            products = " ".join(feature.qualifiers.get("product", [])).lower()

            is_dloop = (
                feature.type == "D-loop"
                or "control region" in notes
                or "d-loop" in notes
                or "control region" in products
                or "d-loop" in products
            )

            if is_dloop:
                dloop_seq = feature.extract(record.seq)
                dloop_id = f"{organism}_CR{cr_index}"
                dloop_rec = SeqRecord(dloop_seq, id=dloop_id, description="")
                dloop_records.append(dloop_rec)
                cr_index += 1

    if not dloop_records:
        raise ValueError(f"No D-loop / Control Region features found in {gb_path}")

    SeqIO.write(dloop_records, query_fasta_path, "fasta")
    print(f"[Block 1] Extracted {len(dloop_records)} Control Region sequences to {query_fasta_path}")


def find_mitofinder_gb_files(input_dir):
    gb_files = []
    for root, _, files in os.walk(input_dir):
        if "Final_Results" in root:
            for file in files:
                if file.endswith("_mtDNA_contig.gb"):
                    gb_files.append(os.path.join(root, file))
    return sorted(gb_files)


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


def get_noncoding_intervals(record):
    seq_len = len(record.seq)
    coding_features = [
        f for f in record.features if f.type in ("CDS", "tRNA", "rRNA")
    ]
    coding_features.sort(key=lambda f: int(f.location.start))

    intervals = []
    current_pos = 0

    for feat in coding_features:
        f_start = int(feat.location.start)
        f_end = int(feat.location.end)
        if f_start > current_pos:
            intervals.append((current_pos, f_start))
        if f_end > current_pos:
            current_pos = f_end

    if current_pos < seq_len:
        intervals.append((current_pos, seq_len))

    return intervals


def detect_control_regions(record, blast_out_path, min_hit_length):
    noncoding_intervals = get_noncoding_intervals(record)
    confirmed_regions = {}

    with open(blast_out_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            qseqid = cols[0]
            align_len = int(cols[3])
            sstart = int(cols[8])
            send = int(cols[9])
            bitscore = float(cols[11])

            if align_len < min_hit_length:
                continue

            hit_start_0based = min(sstart, send) - 1
            hit_end_0based = max(sstart, send)
            strand = 1 if sstart < send else -1

            for iv_start, iv_end in noncoding_intervals:
                overlap_start = max(hit_start_0based, iv_start)
                overlap_end = min(hit_end_0based, iv_end)
                overlap_len = overlap_end - overlap_start

                if overlap_len >= min_hit_length:
                    key = (iv_start, iv_end)
                    if key not in confirmed_regions or bitscore > confirmed_regions[key]["bitscore"]:
                        confirmed_regions[key] = {
                            "start_0based": iv_start,
                            "end_0based": iv_end,
                            "blast_start_1based": min(sstart, send),
                            "blast_end_1based": max(sstart, send),
                            "strand": strand,
                            "best_query": qseqid,
                            "align_len": align_len,
                            "bitscore": bitscore,
                        }

    return [confirmed_regions[k] for k in sorted(confirmed_regions.keys())]



def add_dloop_features_and_save(gb_path, control_regions, output_gb_path, species_name):
    record = SeqIO.read(gb_path, "genbank")

    species_clean = species_name.replace("_", " ")
    record.id = species_name
    record.name = species_name[:16]
    record.description = f"{species_clean} mitochondrion, complete genome"
    record.annotations["source"] = f"mitochondrion {species_clean}"
    record.annotations["organism"] = species_clean
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "circular"

    has_source_feature = any(f.type == "source" for f in record.features)
    if not has_source_feature:
        source_feature = SeqFeature(
            location=FeatureLocation(0, len(record.seq), strand=1),
            type="source",
            qualifiers={
                "organism": [species_clean],
                "organelle": ["mitochondrion"],
                "mol_type": ["genomic DNA"],
            },
        )
        record.features.insert(0, source_feature)

    for idx, cr in enumerate(control_regions, start=1):
        cr_label = f"CR{idx}"
        location = FeatureLocation(
            cr["start_0based"], cr["end_0based"], strand=cr["strand"]
        )
        dloop_feature = SeqFeature(
            location=location,
            type="D-loop",
            qualifiers={"note": [cr_label], "product": [cr_label]},
        )
        record.features.append(dloop_feature)

    record.features.sort(key=lambda f: int(f.location.start))
    SeqIO.write(record, output_gb_path, "genbank")


def process_genbank_manifest_species(
    manifest_path, genbank_dir, output_dir, query_fasta, log_dir, min_hit_length, report=None
):
    if not os.path.exists(manifest_path):
        print(f"Manifest not found ({manifest_path}). Skipping GenBank species copy.")
        return

    with open(manifest_path, newline="", encoding="utf-8") as csvfile:
        lines = list(csv.DictReader(csvfile))

    for line in lines:
        if line["source"].strip().lower() != "genbank":
            continue

        accession = line["accession"].strip()
        species_clean = line["species"].strip()
        species_name = species_clean.replace(" ", "_")
        src_gb = os.path.join(genbank_dir, f"{accession}.gb")
        output_gb_path = os.path.join(output_dir, f"{species_name}.gb")

        if not os.path.exists(src_gb):
            print(f"[Warning] GenBank file not found for {species_clean}: {src_gb}")
            continue

        record = SeqIO.read(src_gb, "genbank")
        record.annotations["topology"] = "circular"
        record.annotations["molecule_type"] = "DNA"

        existing_dloops = [f for f in record.features if f.type == "D-loop"]
        if existing_dloops:
            for idx, feat in enumerate(existing_dloops, start=1):
                cr_label = f"CR{idx}"
                feat.qualifiers["note"] = [cr_label]
                feat.qualifiers["product"] = [cr_label]
                if report is not None:
                    start_1 = int(feat.location.start) + 1
                    end_1 = int(feat.location.end)
                    cr_len = end_1 - int(feat.location.start)
                    report.write(
                        f"{species_name}\t{cr_label}\t{start_1}\t{end_1}\t{cr_len}\t"
                        f"GenBank_existing\t{accession}\tNA\n"
                    )
            SeqIO.write(record, output_gb_path, "genbank")
            print(
                f"\n>>> {species_name} (GenBank {accession}): kept {len(existing_dloops)} "
                f"existing D-loop feature(s) -> {output_gb_path}"
            )
        else:
            temp_fasta = os.path.join(log_dir, f"{species_name}_genome.fasta")
            blast_out_path = os.path.join(log_dir, f"{species_name}_dloop_blast.tsv")
            SeqIO.write(record, temp_fasta, "fasta")
            run_blastn(query_fasta, temp_fasta, blast_out_path)
            os.remove(temp_fasta)

            control_regions = detect_control_regions(record, blast_out_path, min_hit_length)
            for idx, cr in enumerate(control_regions, start=1):
                cr_label = f"CR{idx}"
                dloop_feature = SeqFeature(
                    location=FeatureLocation(cr["start_0based"], cr["end_0based"], strand=cr["strand"]),
                    type="D-loop",
                    qualifiers={"note": [cr_label], "product": [cr_label]},
                )
                record.features.append(dloop_feature)
                if report is not None:
                    start_1 = cr["start_0based"] + 1
                    end_1 = cr["end_0based"]
                    cr_len = end_1 - cr["start_0based"]
                    blast_range = f"{cr['blast_start_1based']}..{cr['blast_end_1based']}"
                    report.write(
                        f"{species_name}\t{cr_label}\t{start_1}\t{end_1}\t{cr_len}\t"
                        f"{blast_range}\t{cr['best_query']}\t{cr['bitscore']}\n"
                    )
            record.features.sort(key=lambda f: int(f.location.start))
            SeqIO.write(record, output_gb_path, "genbank")
            print(
                f"\n>>> {species_name} (GenBank {accession}): annotated {len(control_regions)} "
                f"Control Region(s) -> {output_gb_path}"
            )


def main():
    os.makedirs(args.output_dir, exist_ok=True)
    os.makedirs(args.log_dir, exist_ok=True)

    extract_dloops_from_gb(args.reference, args.query_fasta)

    gb_files = find_mitofinder_gb_files(args.input_dir)
    if not gb_files:
        raise FileNotFoundError(f"No *_mtDNA_contig.gb files found inside {args.input_dir}")

    summary_path = os.path.join(args.log_dir, "summary_dloop.tsv")
    with open(summary_path, "w", encoding="utf-8") as report:
        report.write(
            "species\tcr_label\tstart_1based\tend_1based\tlength_bp\t"
            "blast_hit_range\tbest_ref_query\tbitscore\n"
        )

        for gb_path in gb_files:
            filename = os.path.basename(gb_path)
            species_name = filename.replace("_mtDNA_contig.gb", "")

            record = SeqIO.read(gb_path, "genbank")
            temp_fasta = os.path.join(args.log_dir, f"{species_name}_genome.fasta")
            blast_out_path = os.path.join(args.log_dir, f"{species_name}_dloop_blast.tsv")
            output_gb_path = os.path.join(args.output_dir, f"{species_name}.gb")

            SeqIO.write(record, temp_fasta, "fasta")
            run_blastn(args.query_fasta, temp_fasta, blast_out_path)
            os.remove(temp_fasta)

            control_regions = detect_control_regions(
                record, blast_out_path, args.min_hit_length
            )

            add_dloop_features_and_save(
                gb_path, control_regions, output_gb_path, species_name
            )

            print(f"\n>>> {species_name}: found {len(control_regions)} Control Region(s)")
            for idx, cr in enumerate(control_regions, start=1):
                cr_label = f"CR{idx}"
                start_1 = cr["start_0based"] + 1
                end_1 = cr["end_0based"]
                cr_len = end_1 - cr["start_0based"]
                blast_range = f"{cr['blast_start_1based']}..{cr['blast_end_1based']}"
                print(
                    f"    {cr_label}: {start_1}..{end_1} ({cr_len} bp) "
                    f"[BLAST hit: {blast_range} with {cr['best_query']}, bitscore={cr['bitscore']}]"
                )
                report.write(
                    f"{species_name}\t{cr_label}\t{start_1}\t{end_1}\t{cr_len}\t"
                    f"{blast_range}\t{cr['best_query']}\t{cr['bitscore']}\n"
                )
            print(f"    Saved GenBank to: {output_gb_path}")

        process_genbank_manifest_species(
            args.manifest,
            args.genbank_dir,
            args.output_dir,
            args.query_fasta,
            args.log_dir,
            args.min_hit_length,
            report=report,
        )

    print(f"\n[Done] All GenBank files with D-loop saved to {args.output_dir}")
    print(f"[Done] Summary report saved to {summary_path}")


if __name__ == "__main__":
    main()
