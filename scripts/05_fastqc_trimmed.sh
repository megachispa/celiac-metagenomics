
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

INDIR="$ROOT/trimmed"
OUTDIR="$ROOT/quality_control/fastqc_trimmed"

THREADS=2

mkdir -p "$OUTDIR"

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

for RUN in "$@"; do

    echo "Processing trimmed reads: $RUN"
    date

    fastqc \
        --threads "$THREADS" \
        --outdir "$OUTDIR" \
        "$INDIR/${RUN}_1.trimmed.fastq.gz" \
        "$INDIR/${RUN}_2.trimmed.fastq.gz"

    echo "FastQC completed: $RUN"

done

echo "All requested trimmed samples processed successfully."
date
