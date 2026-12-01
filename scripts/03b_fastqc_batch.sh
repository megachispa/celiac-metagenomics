
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

cd "$ROOT"

if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

for RUN in "$@"; do

    echo "Waiting for download: $RUN"
    date

    deadline=$((SECONDS + 43200))

    while [[ ! -s "fastq/${RUN}_1.fastq.gz" ||
             ! -s "fastq/${RUN}_2.fastq.gz" ]]; do

        if (( SECONDS >= deadline )); then
            echo "ERROR: Waiting time exceeded for $RUN"
            exit 1
        fi

        sleep 60

    done

    echo "Both FASTQ files are ready: $RUN"

    bash scripts/03_fastqc.sh "$RUN"

done

echo "Batch quality control completed."
date
