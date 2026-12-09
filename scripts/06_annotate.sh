#!/usr/bin/env bash
set -euo pipefail

THREADS=8
POS_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        -t|--threads)
            if [[ $# -lt 2 || -z "$2" || "$2" =~ ^- ]]; then
                echo "Error: missing thread count after $1" >&2
                exit 1
            fi
            THREADS="$2"
            shift 2
            ;;
        -h|--help)
            echo "Usage: $0 [options] [manifest] [standardized_dir] [reference_gb] [output_dir]"
            echo "  -t, --threads N   number of CPU threads (default: 8)"
            exit 0
            ;;
        *)
            POS_ARGS+=("$1")
            shift
            ;;
    esac
done

MANIFEST="${POS_ARGS[0]:-$PWD/manifest/sampling.csv}"
ASSEMBLIES_DIR="${POS_ARGS[1]:-$PWD/results/05_standardize/standardized}"
REFERENCES="${POS_ARGS[2]:-$PWD/data/references/reference.gb}"
OUTPUT="${POS_ARGS[3]:-$PWD/results/06_annotation}"
IMAGE="${MITOFINDER_SIF:-$HOME/programas/containers/mitofinder_biocontainers_1.4.1.sif}"
MITFI_LOCAL="${MITFI_DIR:-$HOME/programas/MitoFinder/mitfi}"

if [[ ! "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: threads must be an integer greater than 0" >&2
    exit 1
fi

for filepath in "$MANIFEST" "$REFERENCES" "$IMAGE"; do
    if [[ ! -s "$filepath" ]]; then
        echo "Error: file not found or empty: $filepath" >&2
        exit 1
    fi
done

if [[ ! -d "$ASSEMBLIES_DIR" ]]; then
    echo "Error: directory not found: $ASSEMBLIES_DIR" >&2
    exit 1
fi

if [[ ! -d "$OUTPUT" ]]; then
    mkdir -p "$OUTPUT"
    echo "Created directory: $OUTPUT"
fi

MANIFEST=$(realpath -e "$MANIFEST")
ASSEMBLIES_DIR=$(realpath -e "$ASSEMBLIES_DIR")
REFERENCES=$(realpath -e "$REFERENCES")
OUTPUT=$(realpath -e "$OUTPUT")
REF_DIR=$(dirname "$REFERENCES")
MITFI_LOCAL=$(realpath -e "$MITFI_LOCAL")

mapfile -t SAMPLES < <(
python3 - "$MANIFEST" <<'PY'
import csv, sys

manifest = sys.argv[1]

with open(manifest, newline="", encoding="utf-8") as file:
    reader = csv.DictReader(file)
    for line in reader:
        if line["source"].strip().lower() == "sra":
            accession = line["accession"].strip()
            species = line["species"].strip()
            print(f"{accession}\t{species}")
PY
)

for row in "${SAMPLES[@]}"; do
    IFS=$'\t' read -r accession species <<< "$row"
    SAMPLE_ID="${species// /_}"
    ASSEMBLY="$ASSEMBLIES_DIR/${SAMPLE_ID}_mitogenome.fasta"

    if [[ ! -s "$ASSEMBLY" ]]; then
        echo "Error: missing or empty assembly: $ASSEMBLY" >&2
        exit 1
    fi

    echo "Running MitoFinder annotation for: $species"

    apptainer exec --cleanenv --writable-tmpfs \
        --bind "$ASSEMBLIES_DIR:$ASSEMBLIES_DIR" \
        --bind "$REF_DIR:$REF_DIR" \
        --bind "$OUTPUT:$OUTPUT" \
        --bind "$MITFI_LOCAL:/usr/local/bin/mitfi" \
        --pwd "$OUTPUT" "$IMAGE" \
        sh -c '
            set -e
            touch /usr/local/bin/install.sh.ok
            cat > /usr/local/bin/Mitofinder.config <<EOF
megahitfolder = /usr/local/bin/
blastfolder = /usr/local/bin/
idbafolder = /usr/local/bin/
metaspadesfolder = /usr/local/bin/
arwenfolder = /usr/local/bin/
trnascanfolder = /usr/local/bin/
mitfifolder = /usr/local/bin/mitfi/
EOF
            exec mitofinder -j "$1" -a "$2" -r "$3" -o 2 -p "$4" -t mitfi --override
        ' sh "$SAMPLE_ID" "$ASSEMBLY" "$REFERENCES" "$THREADS"

    echo "Finished annotation for: $species"
done
