
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

METADATA="$ROOT/metadata/pilot_samples.tsv"
ENA="$ROOT/metadata/ena_runs.tsv"
OUTDIR="$ROOT/fastq"

MAX_ATTEMPTS=20
MAX_BAD_FILES=3
RETRY_DELAY=60

mkdir -p "$OUTDIR"

# Require explicit sample accessions
if [[ $# -eq 0 ]]; then
    echo "Usage: $0 SRR_ID [SRR_ID ...]"
    exit 1
fi

# Prevent simultaneous downloads
exec 9>"$OUTDIR/.download.lock"

if ! flock -n 9; then
    echo "ERROR: Another download is already running."
    exit 1
fi

# Extract URLs, MD5 checksums and exact file sizes
manifest=$(python3 - "$METADATA" "$ENA" "$@" <<'PY'
import csv
import sys

metadata, ena, *targets = sys.argv[1:]

with open(metadata) as f:
    selected = {
        r["run"]
        for r in csv.DictReader(f, delimiter="\t")
    }

with open(ena) as f:
    runs = {
        r["run_accession"]: r
        for r in csv.DictReader(f, delimiter="\t")
    }

for run in dict.fromkeys(targets):

    if run not in selected:
        raise ValueError(f"Run not selected: {run}")

    row = runs[run]

    urls = row["fastq_ftp"].split(";")
    checksums = row["fastq_md5"].split(";")
    sizes = row["fastq_bytes"].split(";")

    if not len(urls) == len(checksums) == len(sizes) == 2:
        raise ValueError(f"Invalid paired-end metadata: {run}")

    for url, md5, size in zip(urls, checksums, sizes):

        url = url.strip()
        md5 = md5.strip()

        for prefix in ("ftp://", "https://", "http://"):
            url = url.removeprefix(prefix)

        url = "http://" + url

        print(run, url, md5, int(size), sep="\t")
PY
)

# Check file integrity
verify_md5() {
    printf '%s  %s\n' "$1" "$2" |
        md5sum --check --status
}

# Download and verify each FASTQ file
while IFS=$'\t' read -r run url md5 expected_size; do

    filename="${url##*/}"
    output="$OUTDIR/$filename"
    partial="$output.part"

    attempts=0
    bad_files=0

    echo
    echo "Processing: $run / $filename"
    date

    # Skip existing verified files
    if [[ -f "$output" ]]; then

        if [[ $(stat -c %s "$output") -eq $expected_size ]] &&
            verify_md5 "$md5" "$output"; then

            echo "Already downloaded and verified."
            continue
        else
            echo "ERROR: Existing final file failed verification."
            exit 1
        fi

    fi

    # Retry until the file is successfully verified
    while true; do

        if [[ -f "$partial" ]]; then

            actual_size=$(stat -c %s "$partial")

            if [[ $actual_size -eq $expected_size ]]; then

                if verify_md5 "$md5" "$partial"; then

                    mv "$partial" "$output"
                    echo "MD5 verification: PASSED"
                    break

                else

                    echo "MD5 verification failed."
                    echo "Removing corrupted partial file."

                    rm -- "$partial"
                    bad_files=$((bad_files + 1))

                fi

            elif [[ $actual_size -gt $expected_size ]]; then

                echo "Partial file exceeds expected size."
                rm -- "$partial"
                bad_files=$((bad_files + 1))

            fi

        fi

        if [[ $bad_files -ge $MAX_BAD_FILES ]]; then
            echo "ERROR: Repeated integrity failures."
            exit 1
        fi

        if [[ $attempts -ge $MAX_ATTEMPTS ]]; then
            echo "ERROR: Maximum download attempts reached."
            exit 1
        fi

        attempts=$((attempts + 1))

        echo "Download attempt $attempts/$MAX_ATTEMPTS"

        if wget \
            --continue \
            --tries=1 \
            --timeout=60 \
            --output-document="$partial" \
            "$url"; then

            echo "Download finished. Checking integrity."

        else

            echo "Download interrupted or unsuccessful."

        fi

        # Immediately verify a fully downloaded file
        if [[ -f "$partial" ]] &&
            [[ $(stat -c %s "$partial") -ge $expected_size ]]; then
            continue
        fi

        echo "Retrying in $RETRY_DELAY seconds."
        sleep "$RETRY_DELAY"

    done

done <<< "$manifest"

echo
echo "All requested FASTQ files downloaded and verified."
date
