
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

DB="/mnt/tank/scratch/partition-metagenomics/databases/kraken2/standard_8GB_2025oct"

INDIR="$ROOT/results/kraken2"
OUTDIR="$ROOT/results/bracken"

mkdir -p "$OUTDIR"

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

for RUN in "$@"; do

    echo "Processing: $RUN"
    date

    bracken \
        -d "$DB" \
        -i "$INDIR/${RUN}.report.txt" \
        -o "$OUTDIR/${RUN}.species.tsv" \
        -r 150 \
        -l S \
        -t 10

    echo "Bracken completed: $RUN"
    date

done

echo "All requested samples processed successfully."
date
