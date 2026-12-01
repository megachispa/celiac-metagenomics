#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."

LOG="logs/fastp_batch_01.log"

echo "Waiting for fastp to finish..."
date

deadline=$((SECONDS + 43200))

until grep -q "^All requested samples processed successfully." "$LOG"; do
    if (( SECONDS >= deadline )); then
        echo "ERROR: Waiting time exceeded."
        exit 1
    fi
    sleep 60
done

echo "fastp completed successfully."
date

# Run FastQC on the remaining four samples
bash scripts/05_fastqc_trimmed.sh \
    $(tail -n +2 metadata/batches/batch_01.txt)

# Generate combined MultiQC report
multiqc quality_control/fastqc_trimmed \
    -o quality_control/multiqc_trimmed \
    -n batch_01_trimmed_multiqc.html \
    -f

echo "Batch 1 preprocessing and QC completed."
date
