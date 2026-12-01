
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

DB="/mnt/tank/scratch/partition-metagenomics/databases/kraken2/standard_8GB_2025oct"

INDIR="$ROOT/trimmed"
OUTDIR="$ROOT/results/kraken2"

THREADS=4

mkdir -p "$OUTDIR"

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

kraken2 --version

for RUN in "$@"; do

    echo "Processing: $RUN"
    date

    kraken2 \
        --db "$DB" \
        --threads "$THREADS" \
        --paired \
        --gzip-compressed \
        --confidence 0 \
        --report "$OUTDIR/${RUN}.report.txt" \
        --output /dev/null \
        "$INDIR/${RUN}_1.trimmed.fastq.gz" \
        "$INDIR/${RUN}_2.trimmed.fastq.gz"

    echo "Kraken2 completed: $RUN"
    date

done

echo "All requested samples processed successfully."
date
