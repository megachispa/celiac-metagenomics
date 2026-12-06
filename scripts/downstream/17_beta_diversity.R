
# Beta diversity analysis
# Celiac disease metagenomics project

library(vegan)
library(permute)

set.seed(42)

# 1. Load abundance matrix and metadata

abundance <- read.delim(
    "results/abundance/species_relative_abundance_filtered.tsv",
    check.names = FALSE
)

metadata <- read.delim(
    "results/summary/taxonomic_classification.tsv"
)

relative <- as.matrix(abundance[, -(1:2)])

# Transpose: samples as rows, species as columns

community <- t(relative)
colnames(community) <- abundance$taxonomy_id

stopifnot(
    nrow(community) == 30,
    !anyDuplicated(metadata$Sample),
    setequal(rownames(community), metadata$Sample),
    all(is.finite(community)),
    all(community >= 0),
    all(colSums(relative) > 0)
)

# 2. Arrange metadata

metadata <- metadata[
    match(rownames(community), metadata$Sample),
]

metadata$Group <- factor(
    metadata$Group,
    levels = c("CD-V2", "CD-V4", "HC")
)

metadata$Participant <- factor(metadata$Participant)

stopifnot(
    identical(rownames(community), metadata$Sample),
    !anyNA(metadata$Group),
    all(table(metadata$Group) == 10)
)

# 3. Calculate Bray-Curtis dissimilarity

bray <- vegdist(community, method = "bray")

dir.create(
    "results/diversity",
    recursive = TRUE,
    showWarnings = FALSE
)

write.table(
    as.matrix(bray),
    "results/diversity/bray_curtis_matrix.tsv",
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

# 4. Perform PCoA
# Lingoes correction for negative eigenvalues

pcoa <- wcmdscale(
    bray,
    k = 2,
    eig = TRUE,
    add = "lingoes"
)

explained <- 100 * pcoa$eig[1:2] /
    sum(pcoa$eig[pcoa$eig > 0])

coordinates <- data.frame(
    metadata[, c("Sample", "Participant", "Group")],
    PCoA1 = pcoa$points[, 1],
    PCoA2 = pcoa$points[, 2]
)

write.table(
    coordinates,
    "results/diversity/pcoa_coordinates.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 5. PERMANOVA: untreated CD vs healthy controls

baseline <- metadata$Group %in% c("CD-V2", "HC")

meta_baseline <- droplevels(metadata[baseline, ])

bray_baseline <- vegdist(
    community[baseline, ],
    method = "bray"
)

test_baseline <- adonis2(
    bray_baseline ~ Group,
    data = meta_baseline,
    permutations = 999
)

# 6. PERMANOVA: before vs after GFD

paired <- metadata$Group %in% c("CD-V2", "CD-V4")

meta_paired <- droplevels(metadata[paired, ])

stopifnot(
    all(table(
        meta_paired$Participant,
        meta_paired$Group
    ) == 1)
)

bray_paired <- vegdist(
    community[paired, ],
    method = "bray"
)

# Restrict permutations within each patient

paired_permutations <- how(
    nperm = 999,
    blocks = meta_paired$Participant
)

# Account for differences between patients

test_paired <- adonis2(
    bray_paired ~ Participant + Group,
    data = meta_paired,
    permutations = paired_permutations,
    by = "terms"
)

# 7. Check differences in dispersion

disp_baseline <- betadisper(
    bray_baseline,
    meta_baseline$Group
)

disp_test_baseline <- permutest(
    disp_baseline,
    permutations = 999
)

disp_paired <- betadisper(
    bray_paired,
    meta_paired$Group
)

disp_test_paired <- permutest(
    disp_paired,
    permutations = paired_permutations
)

# 8. Summarize statistical results

results <- data.frame(
    Comparison = c(
        "CD-V2 vs HC",
        "CD-V4 vs CD-V2"
    ),
    R2 = c(
        test_baseline["Model", "R2"],
        test_paired["Group", "R2"]
    ),
    F_statistic = c(
        test_baseline["Model", "F"],
        test_paired["Group", "F"]
    ),
    P_value = c(
        test_baseline["Model", "Pr(>F)"],
        test_paired["Group", "Pr(>F)"]
    ),
    Dispersion_p_value = c(
        disp_test_baseline$tab[1, "Pr(>F)"],
        disp_test_paired$tab[1, "Pr(>F)"]
    )
)

results$FDR <- p.adjust(
    results$P_value,
    method = "BH"
)

write.table(
    results,
    "results/diversity/permanova_results.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 9. Visualize PCoA

colours <- c(
    "CD-V2" = "#467FA5",
    "CD-V4" = "#D5A343",
    "HC" = "#32956B"
)

plot_pcoa <- function() {

    par(mar = c(5, 5, 3, 2))

    plot(
        coordinates$PCoA1,
        coordinates$PCoA2,
        type = "n",
        asp = 1,
        xlab = sprintf(
            "PCoA 1 (%.1f%%)", explained[1]
        ),
        ylab = sprintf(
            "PCoA 2 (%.1f%%)", explained[2]
        ),
        main = "Bray-Curtis dissimilarity"
    )

    abline(
        h = 0, v = 0,
        col = "grey85",
        lty = 2
    )

    # Connect samples from the same patient

    patients <- unique(
        coordinates$Participant[
            coordinates$Group == "CD-V2"
        ]
    )

    for (patient in patients) {

        a <- coordinates[
            coordinates$Participant == patient &
            coordinates$Group == "CD-V2", ]

        b <- coordinates[
            coordinates$Participant == patient &
            coordinates$Group == "CD-V4", ]

        segments(
            a$PCoA1, a$PCoA2,
            b$PCoA1, b$PCoA2,
            col = "grey70"
        )
    }

    points(
        coordinates$PCoA1,
        coordinates$PCoA2,
        col = colours[as.character(coordinates$Group)],
        pch = 19,
        cex = 1.4
    )

    legend(
        "topright",
        legend = c(
            "CD before GFD",
            "CD after GFD",
            "Healthy controls"
        ),
        col = colours,
        pch = 19,
        bty = "n",
        cex = 0.85
    )
}

# 10. Save figures

dir.create("figures", showWarnings = FALSE)

pdf(
    "figures/beta_diversity_pcoa.pdf",
    width = 8,
    height = 6
)

plot_pcoa()
dev.off()

png(
    "figures/beta_diversity_pcoa.png",
    width = 8,
    height = 6,
    units = "in",
    res = 300
)

plot_pcoa()
dev.off()

# 11. Save software versions

capture.output(
    sessionInfo(),
    file = "results/diversity/session_info.txt"
)

# 12. Print results

cat("\nPercentage explained by PCoA axes:\n")
print(explained)

cat("\nPERMANOVA: CD before GFD vs healthy controls\n")
print(test_baseline)

cat("\nPERMANOVA: CD before vs after GFD\n")
print(test_paired)

cat("\nSummary of statistical comparisons:\n")
print(results, row.names = FALSE)

cat("\nBeta diversity analysis completed.\n")

