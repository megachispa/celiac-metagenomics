
# Taxonomic filtering
# Celiac disease metagenomics project

# 1. Load the unfiltered abundance matrix
abundance <- read.delim(
    "results/abundance/species_counts_unfiltered.tsv",
    check.names = FALSE,
    quote = "",
    comment.char = ""
)

counts <- as.matrix(abundance[, -(1:2)])
taxids <- as.character(abundance$taxonomy_id)

stopifnot(
    ncol(counts) == 30,
    !anyDuplicated(taxids),
    all(is.finite(counts)),
    all(counts >= 0)
)

# 2. Load taxonomy IDs and their parent IDs
nodes <- read.delim(
    pipe("cut -f1,3 reference/taxonomy/nodes.dmp"),
    header = FALSE,
    col.names = c("taxid", "parent"),
    colClasses = "character",
    quote = "",
    comment.char = ""
)

stopifnot(
    !anyDuplicated(nodes$taxid),
    all(taxids %in% nodes$taxid)
)

# 3. Define major taxonomic groups
targets <- c(
    "2" = "Bacteria",
    "2157" = "Archaea",
    "10239" = "Viruses",
    "9606" = "Human",
    "4751" = "Fungi",
    "2759" = "Other eukaryotes"
)

stopifnot(all(names(targets) %in% nodes$taxid))

# 4. Trace each species through its ancestors
current <- taxids
group <- rep(NA_character_, length(taxids))

for (step in seq_len(100)) {

    active <- which(is.na(group))

    if (length(active) == 0) break

    hits <- unname(targets[current[active]])
    found <- !is.na(hits)

    group[active[found]] <- hits[found]

    # Taxa reaching the root without a target group
    at_root <- active[current[active] == "1"]
    group[at_root] <- "Other"

    # Move remaining taxa to their parent nodes
    active <- which(is.na(group))

    if (length(active) == 0) break

    idx <- match(current[active], nodes$taxid)

    stopifnot(!anyNA(idx))

    current[active] <- nodes$parent[idx]
}

stopifnot(!anyNA(group))

# 5. Summarize taxonomic groups
summary_table <- aggregate(
    . ~ Taxonomic_group,
    data = data.frame(
        Taxonomic_group = group,
        Taxa = rep(1, length(group)),
        Estimated_read_pairs = rowSums(counts)
    ),
    FUN = sum
)

summary_table$Percentage <- round(
    100 * summary_table$Estimated_read_pairs /
        sum(counts),
    5
)

cat("\nTaxonomic composition before filtering:\n")
print(summary_table, row.names = FALSE)

# 6. Save annotated taxonomy
taxonomy <- data.frame(
    taxonomy_id = taxids,
    species_name = abundance$species_name,
    Taxonomic_group = group
)

write.table(
    taxonomy,
    "results/abundance/species_taxonomy_annotated.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 7. Retain bacteria and archaea
keep <- group %in% c("Bacteria", "Archaea")

filtered <- abundance[keep, ]
filtered_counts <- counts[keep, , drop = FALSE]

stopifnot(all(colSums(filtered_counts) > 0))

write.table(
    filtered,
    "results/abundance/species_counts_prokaryotes.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 8. Summarize filtering for each sample
sample_summary <- data.frame(
    Sample = colnames(counts),
    Counts_before = colSums(counts),
    Counts_after = colSums(filtered_counts),
    Species_before = colSums(counts > 0),
    Species_after = colSums(filtered_counts > 0),
    Retained_pct = round(
        100 * colSums(filtered_counts) /
            colSums(counts),
        5
    )
)

write.table(
    sample_summary,
    "results/abundance/taxonomic_filtering_summary.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    summary_table,
    "results/abundance/taxonomic_group_summary.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 9. Print final results
cat("\nTaxonomy IDs before filtering:", nrow(counts), "\n")
cat("Taxonomy IDs after filtering:", sum(keep), "\n")
cat("Excluded taxonomy IDs:", sum(!keep), "\n")

cat("\nRetained estimated read pairs (%):\n")
print(summary(sample_summary$Retained_pct))

cat("\nTaxonomic filtering completed successfully.\n")

