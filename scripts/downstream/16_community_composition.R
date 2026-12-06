
# Species-level community composition
# Celiac disease metagenomics project

# 1. Load relative abundance matrix and sample information

abundance <- read.delim(
    "results/abundance/species_relative_abundance_filtered.tsv",
    check.names = FALSE
)

metadata <- read.delim(
    "results/summary/taxonomic_classification.tsv"
)

relative <- as.matrix(abundance[, -(1:2)])

stopifnot(
    ncol(relative) == 30,
    !anyDuplicated(metadata$Sample),
    setequal(colnames(relative), metadata$Sample),
    all(abs(colSums(relative) - 100) < 1e-6)
)

# 2. Arrange samples by study group

groups <- c("CD-V2", "CD-V4", "HC")

metadata$Group <- factor(
    metadata$Group,
    levels = groups
)

metadata <- metadata[
    order(metadata$Group, metadata$Participant),
]

stopifnot(
    !anyNA(metadata$Group),
    all(table(metadata$Group) == 10)
)

relative <- relative[, metadata$Sample, drop = FALSE]

# 3. Calculate mean relative abundance across all samples

mean_abundance <- rowMeans(relative)

ranking <- order(
    mean_abundance,
    decreasing = TRUE
)

# 4. Calculate mean relative abundance in each group

group_means <- sapply(groups, function(group) {

    rowMeans(
        relative[, metadata$Group == group, drop = FALSE]
    )
})

summary_table <- data.frame(
    taxonomy_id = abundance$taxonomy_id,
    species_name = abundance$species_name,
    Overall_mean_pct = mean_abundance,
    CD_before_GFD_pct = group_means[, "CD-V2"],
    CD_after_GFD_pct = group_means[, "CD-V4"],
    Healthy_controls_pct = group_means[, "HC"]
)

summary_table <- summary_table[ranking, ]

write.table(
    summary_table,
    "results/abundance/species_group_mean_abundance.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 5. Select the ten most abundant species overall

top <- head(ranking, 10)

top_relative <- relative[top, , drop = FALSE]

rownames(top_relative) <- abundance$species_name[top]

# Combine all remaining retained species

other <- colSums(relative[-top, , drop = FALSE])

plot_data <- rbind(
    top_relative,
    Other = other
)

stopifnot(
    all(abs(colSums(plot_data) - 100) < 1e-6)
)

# 6. Define colours

colours <- c(
    hcl.colors(10, "Dark 3"),
    "#D3D3D3"
)

group_titles <- c(
    "CD before GFD",
    "CD after GFD",
    "Healthy controls"
)

# 7. Create the community composition plot

plot_composition <- function() {

    layout(
        matrix(c(1, 1, 1, 2), nrow = 1),
        widths = c(1, 1, 1, 1.5)
    )

    par(mar = c(5, 4, 3, 1))

    positions <- barplot(
        plot_data,
        col = colours,
        border = NA,
        ylim = c(0, 100),
        space = rep(c(1.5, rep(0.2, 9)), 3),
        names.arg = sub(
            "MARCO ", "", metadata$Participant
        ),
        las = 2,
        cex.names = 0.7,
        ylab = "Relative abundance (%)"
    )

    for (i in seq_along(groups)) {

        selected <- metadata$Group == groups[i]

        mtext(
            group_titles[i],
            side = 3,
            at = mean(positions[selected]),
            line = 0.5,
            cex = 0.8
        )
    }

    mtext("Participant ID", side = 1, line = 3.5)

    par(mar = c(0, 0, 0, 0))

    plot.new()

    legend(
        "center",
        legend = rownames(plot_data),
        fill = colours,
        border = NA,
        bty = "n",
        cex = 0.9
    )
}

# 8. Save figures

dir.create("figures", showWarnings = FALSE)

pdf(
    "figures/species_composition.pdf",
    width = 14,
    height = 6
)

plot_composition()
dev.off()

png(
    "figures/species_composition.png",
    width = 14,
    height = 6,
    units = "in",
    res = 300
)

plot_composition()
dev.off()

# 9. Print the ten most abundant species

cat("\nTop 10 species by mean relative abundance:\n")

print(
    head(summary_table, 10),
    row.names = FALSE,
    digits = 4
)

cat("\nCommunity composition analysis completed.\n")

