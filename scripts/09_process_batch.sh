
#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

BATCH="${1:-}"

if [[ ! "$BATCH" =~ ^0[1-6]$ ]]; then
    echo "Usage: $0 BATCH_NUMBER (01-06)"
    exit 1
fi

LIST="metadata/batches/batch_${BATCH}.txt"

if [[ ! -s "$LIST" ]]; then
    echo "ERROR: Batch list not found: $LIST"
    exit 1
fi

mapfile -t RUNS < "$LIST"

if [[ ${#RUNS[@]} -ne 5 ]]; then
    echo "ERROR: Expected five samples."
    exit 1
fi

mkdir -p logs results/summary

# Prevent two master pipelines from running simultaneously
exec 9>logs/.pipeline.lock

if ! flock -n 9; then
    echo "ERROR: Another batch pipeline is running."
    exit 1
fi

# Check sample IDs and prepare batch-specific report lists
RAW_QC=()
TRIMMED_QC=()

for RUN in "${RUNS[@]}"; do

    if [[ ! "$RUN" =~ ^SRR[0-9]+$ ]]; then
        echo "ERROR: Invalid sample ID: $RUN"
        exit 1
    fi

    if [[ -e "results/bracken/${RUN}.species.tsv" ||
          -e "trimmed/${RUN}_1.trimmed.fastq.gz" ||
          -e "trimmed/${RUN}_2.trimmed.fastq.gz" ]]; then
        echo "ERROR: Previous processing output exists: $RUN"
        exit 1
    fi

    for READ in 1 2; do
        RAW_QC+=("quality_control/fastqc_raw/${RUN}_${READ}_fastqc.zip")
        TRIMMED_QC+=("quality_control/fastqc_trimmed/${RUN}_${READ}.trimmed_fastqc.zip")
    done

done

echo "Starting batch $BATCH"
date
printf '%s\n' "${RUNS[@]}"

# STEP 1: Download sequencing data
echo "STEP 1: Download and MD5 verification"
bash scripts/02_download_fastq.sh "${RUNS[@]}"

# STEP 2: Raw read quality control
echo "STEP 2: Raw FastQC"
bash scripts/03_fastqc.sh "${RUNS[@]}"

# STEP 3: Raw MultiQC report
echo "STEP 3: Raw MultiQC"

multiqc "${RAW_QC[@]}" \
    -o "quality_control/multiqc_raw/batch_${BATCH}" \
    -n "batch_${BATCH}_raw_multiqc.html" \
    -f

# STEP 4: Adapter trimming and quality filtering
echo "STEP 4: fastp"
bash scripts/04_fastp.sh "${RUNS[@]}"

# STEP 5: Post-trimming quality control
echo "STEP 5: Trimmed FastQC"
bash scripts/05_fastqc_trimmed.sh "${RUNS[@]}"

# STEP 6: Post-trimming MultiQC report
echo "STEP 6: Trimmed MultiQC"

multiqc "${TRIMMED_QC[@]}" \
    -o "quality_control/multiqc_trimmed/batch_${BATCH}" \
    -n "batch_${BATCH}_trimmed_multiqc.html" \
    -f



# Optional preprocessing-only mode
if [[ "${2:-}" == "--preprocessing-only" ]]; then

    echo "Verifying preprocessing outputs"

    for FILE in "${RAW_QC[@]}" "${TRIMMED_QC[@]}"; do
        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing QC report: $FILE"
            exit 1
        fi
    done

    for RUN in "${RUNS[@]}"; do
        if [[ ! -s "quality_control/fastp/${RUN}_fastp.json" ]]; then
            echo "ERROR: Missing fastp report: $RUN"
            exit 1
        fi
    done

    echo "Batch $BATCH preprocessing completed successfully."
    echo "Kraken2 and Bracken postponed."
    date

    du -sh fastq/ trimmed/
    df -h .

    exit 0
fi


# STEP 7: Taxonomic classification
echo "STEP 7: Kraken2"
bash scripts/07_kraken2.sh "${RUNS[@]}"

# STEP 8: Species abundance estimation
echo "STEP 8: Bracken"
bash scripts/08_bracken.sh "${RUNS[@]}"

# STEP 9: Verify expected output files
echo "STEP 9: Output verification"

for FILE in "${RAW_QC[@]}" "${TRIMMED_QC[@]}"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing QC report: $FILE"
        exit 1
    fi
done

for RUN in "${RUNS[@]}"; do
    for FILE in \
        "quality_control/fastp/${RUN}_fastp.json" \
        "results/kraken2/${RUN}.report.txt" \
        "results/bracken/${RUN}.species.tsv"; do

        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing or empty output: $FILE"
            exit 1
        fi

    done
done

# STEP 10: Summarize classification and human assignments
echo "STEP 10: Classification summary"

SUMMARY="results/summary/batch_${BATCH}_classification.tsv"

(
    printf "Sample\tClassified_%%\tUnclassified_%%\tHuman_%%\tHuman_pairs\n"

    for RUN in "${RUNS[@]}"; do
        awk -F '\t' -v run="$RUN" '
            $5 == 0    {un=$2}
            $5 == 1    {cl=$2}
            $5 == 9606 {h=$2}
            END {
                total=cl+un
                if (total <= 0) exit 1

                printf "%s\t%.2f\t%.2f\t%.5f\t%d\n",
                    run,100*cl/total,100*un/total,
                    100*h/total,h
            }
        ' "results/kraken2/${RUN}.report.txt"
    done
) > "${SUMMARY}.tmp"

mv "${SUMMARY}.tmp" "$SUMMARY"

echo
echo "Classification summary:"
column -t -s $'\t' "$SUMMARY"

echo
echo "Batch $BATCH completed successfully."
date

du -sh fastq/ trimmed/ results/ quality_control/
df -h .
