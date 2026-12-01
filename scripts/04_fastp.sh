
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

INDIR="$ROOT/fastq"
OUTDIR="$ROOT/trimmed"
QCDIR="$ROOT/quality_control/fastp"

THREADS=4

mkdir -p "$OUTDIR" "$QCDIR"

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

# Check that fastp is available
command -v fastp >/dev/null || {
    echo "ERROR: fastp is not available."
    exit 1
}

fastp --version

# Check input files
for RUN in "$@"; do
    for READ in 1 2; do
        FILE="$INDIR/${RUN}_${READ}.fastq.gz"

        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing or empty file: $FILE"
            exit 1
        fi
    done
done

# Process samples sequentially
for RUN in "$@"; do

    echo
    echo "Processing: $RUN"
    date

    fastp \
        --in1 "$INDIR/${RUN}_1.fastq.gz" \
        --in2 "$INDIR/${RUN}_2.fastq.gz" \
        --out1 "$OUTDIR/${RUN}_1.trimmed.fastq.gz" \
        --out2 "$OUTDIR/${RUN}_2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --poly_g_min_len 10 \
        --qualified_quality_phred 15 \
        --unqualified_percent_limit 40 \
        --length_required 50 \
        --thread "$THREADS" \
        --compression 6 \
        --html "$QCDIR/${RUN}_fastp.html" \
        --json "$QCDIR/${RUN}_fastp.json" \
        --dont_overwrite

    echo "fastp completed: $RUN"
    date

done

echo "All requested samples processed successfully."
date
