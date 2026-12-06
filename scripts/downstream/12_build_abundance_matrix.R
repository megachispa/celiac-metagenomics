
# Construction of the species abundance matrix
# Celiac disease metagenomics project

# 1. Load sample metadata and QC summary
metadata <- read.delim("metadata/pilot_samples.tsv")
qc <- read.delim("results/summary/all_samples_qc_summary.tsv")

samples <- metadata$run

stopifnot(
    length(samples) == 30,
    !anyDuplicated(samples),
    !anyDuplicated(qc$Sample),
    setequal(samples, qc$Sample)
)

# 2. Read all Bracken profiles
files <- file.path(
    "results/bracken",
    paste0(samples, ".species.tsv")
)

stopifnot(all(file.exists(files)))

profiles <- lapply(files, function(file) {
    x <- read.delim(file, quote = "", comment.char = "")

    stopifnot(
        nrow(x) > 0,
        !anyNA(x$taxonomy_id),
        !anyNA(x$name),
        !anyDuplicated(x$taxonomy_id),
        all(x$taxonomy_lvl == "S"),
        all(is.finite(x$new_est_reads)),
        all(x$new_est_reads >= 0),
        all(x$new_est_reads == floor(x$new_est_reads))
    )

    x
})

names(profiles) <- samples

# 3. Collect unique taxonomy IDs and species names
taxonomy <- unique(do.call(
    rbind,
    lapply(profiles, function(x) {
        x[, c("taxonomy_id", "name")]
    })
))

stopifnot(!anyDuplicated(taxonomy$taxonomy_id))

taxonomy <- taxonomy[order(taxonomy$taxonomy_id), ]
names(taxonomy)[2] <- "species_name"

# 4. Create an empty count matrix
counts <- matrix(
    0,
    nrow = nrow(taxonomy),
    ncol = length(samples),
    dimnames = list(taxonomy$taxonomy_id, samples)
)

# 5. Fill the matrix with Bracken estimates
for (sample in samples) {
    profile <- profiles[[sample]]

    counts[
        as.character(profile$taxonomy_id),
        sample
    ] <- profile$new_est_reads
}

# 6. Verify that no counts were lost
original_totals <- sapply(
    profiles,
    function(x) sum(x$new_est_reads)
)

qc_ordered <- qc[match(samples, qc$Sample), ]

stopifnot(
    all(colSums(counts) == original_totals),
    all(colSums(counts > 0) == qc_ordered$Species_reported),
    all(colSums(counts) <= qc_ordered$Trimmed_pairs),
    !anyNA(counts)
)

# 7. Save the complete abundance matrix
dir.create(
    "results/abundance",
    recursive = TRUE,
    showWarnings = FALSE
)

abundance <- data.frame(
    taxonomy,
    counts,
    check.names = FALSE
)

write.table(
    abundance,
    "results/abundance/species_counts_unfiltered.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 8. Save the species taxonomy table
write.table(
    taxonomy,
    "results/abundance/species_taxonomy.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 9. Generate a per-sample summary
sample_summary <- data.frame(
    Sample = samples,
    Estimated_read_pairs = colSums(counts),
    Species_reported = colSums(counts > 0)
)

write.table(
    sample_summary,
    "results/abundance/abundance_summary.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 10. Print summary statistics
cat("\nAbundance matrix successfully constructed.\n")
cat("Number of samples:", ncol(counts), "\n")
cat("Unique species-level taxonomy IDs:", nrow(counts), "\n")
cat("Total estimated read pairs:", sum(counts), "\n")
cat("Missing values:", sum(is.na(counts)), "\n")
cat("Zero entries (%):", round(mean(counts == 0) * 100, 2), "\n")

cat("\nPer-sample summary:\n")
print(sample_summary, row.names = FALSE)

cat("\nAll integrity checks passed.\n")

