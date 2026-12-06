
# Exploration of species abundance and prevalence
# Celiac disease metagenomics project

# 1. Load the prokaryotic abundance matrix

data <- read.delim(
    "results/abundance/species_counts_prokaryotes.tsv",
    check.names = FALSE,
    quote = "",
    comment.char = ""
)

counts <- as.matrix(data[, -(1:2)])

stopifnot(
    ncol(counts) == 30,
    all(colSums(counts) > 0),
    all(is.finite(counts)),
    all(counts >= 0)
)

# 2. Calculate relative abundances (%)

relative <- sweep(
    counts,
    2,
    colSums(counts),
    "/"
) * 100

# 3. Calculate species abundance and prevalence

stats <- data.frame(
    taxonomy_id = data$taxonomy_id,
    species_name = data$species_name,
    Total_counts = rowSums(counts),
    Mean_abundance_pct = rowMeans(relative),
    Max_abundance_pct = apply(relative, 1, max),
    Samples_present = rowSums(counts > 0),
    Prevalence_pct = rowMeans(counts > 0) * 100
)

# 4. Save species statistics

write.table(
    stats,
    "results/abundance/species_abundance_prevalence.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 5. Print summary statistics

cat("\nNumber of species-level IDs:",
    nrow(counts), "\n")

cat("\nMean relative abundance (%):\n")
print(summary(stats$Mean_abundance_pct))

cat("\nMaximum relative abundance (%):\n")
print(summary(stats$Max_abundance_pct))

cat("\nNumber of samples per species:\n")
print(summary(stats$Samples_present))

cat("\nSpecies reported in only one sample:",
    sum(stats$Samples_present == 1), "\n")

cat("Species reported in all 30 samples:",
    sum(stats$Samples_present == 30), "\n")

# 6. Explore different filtering thresholds

thresholds <- expand.grid(
    Min_abundance_pct = c(0.001, 0.01, 0.1),
    Min_samples = c(1, 3, 6, 9, 15)
)

thresholds$Species_retained <- NA_integer_
thresholds$Species_retained_pct <- NA_real_
thresholds$Reads_retained_pct <- NA_real_
thresholds$Min_sample_retained_pct <- NA_real_

for (i in seq_len(nrow(thresholds))) {

    keep <- rowSums(
        relative >= thresholds$Min_abundance_pct[i]
    ) >= thresholds$Min_samples[i]

    retained_counts <- colSums(
        counts[keep, , drop = FALSE]
    )

    thresholds$Species_retained[i] <- sum(keep)

    thresholds$Species_retained_pct[i] <- round(
        100 * mean(keep), 2
    )

    thresholds$Reads_retained_pct[i] <- round(
        100 * sum(retained_counts) / sum(counts), 4
    )

    thresholds$Min_sample_retained_pct[i] <- round(
        100 * min(retained_counts / colSums(counts)), 4
    )
}

thresholds <- thresholds[
    order(thresholds$Min_abundance_pct,
          thresholds$Min_samples),
]

cat("\nComparison of filtering thresholds:\n")
print(thresholds, row.names = FALSE)

write.table(
    thresholds,
    "results/abundance/filtering_threshold_comparison.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 7. Visualize abundance and prevalence

dir.create("figures", showWarnings = FALSE)

pdf(
    "figures/abundance_prevalence.pdf",
    width = 10,
    height = 5
)

par(mfrow = c(1, 2))

hist(
    stats$Samples_present,
    breaks = seq(-0.5, 30.5, 1),
    col = "#467FA5",
    border = "white",
    main = "Species prevalence",
    xlab = "Number of samples",
    ylab = "Number of species-level IDs"
)

positive <- stats$Max_abundance_pct > 0

plot(
    stats$Prevalence_pct[positive],
    stats$Max_abundance_pct[positive],
    log = "y",
    pch = 16,
    cex = 0.5,
    col = adjustcolor("#467FA5", alpha.f = 0.25),
    xlab = "Prevalence (%)",
    ylab = "Maximum relative abundance (%)",
    main = "Abundance and prevalence"
)

abline(h = 0.01, col = "red", lty = 2)
abline(v = 10, col = "red", lty = 2)

dev.off()

cat("\nExploratory analysis completed.\n")

