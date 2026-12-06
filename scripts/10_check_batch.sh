
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

BATCH="${1:-}"

if [[ ! "$BATCH" =~ ^0[1-6]$ ]]; then
    echo "Usage: $0 BATCH_NUMBER (01-06)"
    exit 1
fi

mkdir -p results/summary

python3 - "$BATCH" <<'PY'

import csv
import json
import sys
from pathlib import Path

batch = sys.argv[1]

batch_file = Path(f"metadata/batches/batch_{batch}.txt")
runs = batch_file.read_text().split()

if len(runs) != 5 or len(set(runs)) != 5:
    raise ValueError("Expected five unique sample IDs")

output = Path(f"results/summary/batch_{batch}_qc_summary.tsv")

header = [
    "Sample",
    "Raw_pairs",
    "Trimmed_pairs",
    "Retained_pct",
    "Q30_before_pct",
    "Q30_after_pct",
    "Classified_pct",
    "Unclassified_pct",
    "Human_pairs",
    "Human_pct",
    "Species_reported",
    "Nonhuman_species_reported"
]

rows = []

for run in runs:

    # 1. Extract fastp statistics

    with open(f"quality_control/fastp/{run}_fastp.json") as f:
        summary = json.load(f)["summary"]

    before = summary["before_filtering"]
    after = summary["after_filtering"]

    raw_reads = before["total_reads"]
    trimmed_reads = after["total_reads"]

    if raw_reads <= 0 or trimmed_reads <= 0:
        raise ValueError(f"{run}: Invalid read counts")

    if raw_reads % 2 or trimmed_reads % 2:
        raise ValueError(f"{run}: Unexpected paired-end counts")

    raw_pairs = raw_reads // 2
    trimmed_pairs = trimmed_reads // 2

    retained = 100 * trimmed_reads / raw_reads
    q30_before = 100 * before["q30_rate"]
    q30_after = 100 * after["q30_rate"]

    # 2. Extract Kraken2 statistics

    classified = 0
    unclassified = 0
    human = 0

    with open(f"results/kraken2/{run}.report.txt") as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            taxid = fields[4].strip()
            count = int(fields[1])

            if taxid == "0":
                unclassified = count
            elif taxid == "1":
                classified = count
            elif taxid == "9606":
                human = count

    total = classified + unclassified

    # Verify that Kraken2 processed all trimmed pairs

    if total != trimmed_pairs:
        raise ValueError(
            f"{run}: Read count mismatch: "
            f"fastp={trimmed_pairs}, Kraken2={total}"
        )

    classified_pct = 100 * classified / total
    unclassified_pct = 100 * unclassified / total
    human_pct = 100 * human / total

    # 3. Extract Bracken statistics

    with open(f"results/bracken/{run}.species.tsv") as f:
        species = [
            row for row in csv.DictReader(f, delimiter="\t")
            if row["taxonomy_lvl"] == "S"
            and float(row["new_est_reads"]) > 0
        ]

    if not species:
        raise ValueError(f"{run}: Empty Bracken profile")

    species_count = len(species)

    nonhuman_count = sum(
        row["taxonomy_id"] != "9606"
        for row in species
    )

    # 4. Collect all statistics

    rows.append([
        run,
        raw_pairs,
        trimmed_pairs,
        f"{retained:.2f}",
        f"{q30_before:.2f}",
        f"{q30_after:.2f}",
        f"{classified_pct:.2f}",
        f"{unclassified_pct:.2f}",
        human,
        f"{human_pct:.5f}",
        species_count,
        nonhuman_count
    ])

# 5. Save the batch summary

temporary = output.with_suffix(".tmp")

with temporary.open("w", newline="") as f:
    writer = csv.writer(
        f, delimiter="\t", lineterminator="\n"
    )
    writer.writerow(header)
    writer.writerows(rows)

temporary.replace(output)

print(f"Summary saved: {output}")
print(f"Samples successfully checked: {len(rows)}")

PY

echo

column -t -s $'\t' \
    "results/summary/batch_${BATCH}_qc_summary.tsv"

echo
echo "Batch $BATCH verification completed."
date
