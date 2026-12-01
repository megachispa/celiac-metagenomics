#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

INDIR="$ROOT/fastq"
OUTDIR="$ROOT/quality_control/fastqc_raw"

THREADS=2

mkdir -p "$OUTDIR"

# Check that FastQC is available
command -v fastqc >/dev/null || {
    echo "ERROR: FastQC is not available."
    exit 1
}

# Check that sample accessions were provided
if [[ $# -eq 0 ]]; then
    echo "Usage: bash scripts/03_fastqc.sh SRR_ID [SRR_ID ...]"
    exit 1
fi

# Check that both FASTQ files exist
for RUN in "$@"; do
    for READ in 1 2; do
        FILE="$INDIR/${RUN}_${READ}.fastq.gz"

        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing or empty file: $FILE"
            exit 1
        fi
    done
done

# Run FastQC
for RUN in "$@"; do

    echo "Processing: $RUN"
    date

    fastqc \
        --threads "$THREADS" \
        --outdir "$OUTDIR" \
        "$INDIR/${RUN}_1.fastq.gz" \
        "$INDIR/${RUN}_2.fastq.gz"

    echo "FastQC completed: $RUN"

done

echo "All requested samples processed successfully."
date
