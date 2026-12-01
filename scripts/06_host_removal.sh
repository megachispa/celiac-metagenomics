
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

INDIR="$ROOT/trimmed"
OUTDIR="$ROOT/host_depleted"
QCDIR="$ROOT/quality_control/host_removal"

INDEX="/mnt/tank/scratch/partition-metagenomics/databases/bowtie2_db/GRCh38_noalt_as"

THREADS=4

mkdir -p "$OUTDIR" "$QCDIR"

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

for RUN in "$@"; do

    echo "Processing: $RUN"
    date

    R1="$INDIR/${RUN}_1.trimmed.fastq.gz"
    R2="$INDIR/${RUN}_2.trimmed.fastq.gz"

    OUT1="$OUTDIR/${RUN}_1.nonhuman.fastq.gz"
    OUT2="$OUTDIR/${RUN}_2.nonhuman.fastq.gz"

    if [[ ! -s "$R1" || ! -s "$R2" ]]; then
        echo "ERROR: Missing input files for $RUN"
        exit 1
    fi

    if [[ -e "$OUT1" || -e "$OUT2" ]]; then
        echo "ERROR: Output files already exist for $RUN"
        exit 1
    fi

    bowtie2 \
        --very-sensitive-local \
        --reorder \
        -p "$THREADS" \
        -x "$INDEX" \
        -1 "$R1" \
        -2 "$R2" \
        2> "$QCDIR/${RUN}_bowtie2.log" \
    | samtools view -u -f 12 -F 2304 - \
    | samtools fastq \
        -@ 2 \
        -n \
        -1 "$OUT1" \
        -2 "$OUT2" \
        -0 /dev/null \
        -s /dev/null \
        - \
        2> "$QCDIR/${RUN}_samtools.log"

    echo "Host removal completed: $RUN"
    date

done

echo "All requested samples processed successfully."
date
