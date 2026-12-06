
# Abundance and prevalence filtering
# Celiac disease metagenomics project

# 1. Load the prokaryotic abundance matrix

data <- read.delim(
    "results/abundance/species_counts_prokaryotes.tsv",
    check.names = FALSE
)

counts <- as.matrix(data[, -(1:2)])

stopifnot(
    ncol(counts) == 30,
    all(is.finite(counts)),
    all(counts >= 0),
    all(colSums(counts) > 0)
)

# 2. Calculate relative abundance (%) in each sample

relative <- sweep(
    counts, 2, colSums(counts), "/"
) * 100

# 3. Define filtering thresholds

min_abundance <- 0.01
min_samples <- 3

# 4. Identify species that meet both criteria

keep <- rowSums(relative >= min_abundance) >= min_samples

# 5. Filter the count matrix

filtered <- data[keep, ]
filtered_counts <- counts[keep, , drop = FALSE]

stopifnot(
    nrow(filtered_counts) > 0,
    all(colSums(filtered_counts) > 0)
)

# 6. Save the filtered count matrix

write.table(
    filtered,
    "results/abundance/species_counts_filtered.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 7. Recalculate relative abundances after filtering

filtered_relative <- sweep(
    filtered_counts,
    2,
    colSums(filtered_counts),
    "/"
) * 100

# Check that relative abundances sum to 100%
# in each sample

stopifnot(
    all(abs(colSums(filtered_relative) - 100) < 1e-8)
)

relative_table <- data.frame(
    filtered[, 1:2],
    filtered_relative,
    check.names = FALSE
)

write.table(
    relative_table,
    "results/abundance/species_relative_abundance_filtered.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 8. Summarize filtering results for each sample

summary_table <- data.frame(
    Sample = colnames(counts),
    Species_before = colSums(counts > 0),
    Species_after = colSums(filtered_counts > 0),
    Read_pairs_before = colSums(counts),
    Read_pairs_after = colSums(filtered_counts),
    Retained_pct = round(
        100 * colSums(filtered_counts) /
        colSums(counts), 4
    )
)

write.table(
    summary_table,
    "results/abundance/abundance_filtering_summary.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 9. Print overall filtering statistics

cat("\nMinimum relative abundance (%):",
    min_abundance, "\n")

cat("Minimum number of samples:",
    min_samples, "\n")

cat("\nSpecies before filtering:",
    nrow(counts), "\n")

cat("Species after filtering:",
    sum(keep), "\n")

cat("Species excluded:",
    sum(!keep), "\n")

cat("Species retained (%):",
    round(100 * mean(keep), 2), "\n")

cat("Estimated read pairs retained (%):",
    round(100 * sum(filtered_counts) /
    sum(counts), 4), "\n")

cat("\nPer-sample read retention (%):\n")
print(summary(summary_table$Retained_pct))

cat("\nPer-sample filtering results:\n")
print(summary_table, row.names = FALSE)

cat("\nAbundance and prevalence filtering completed.\n")

