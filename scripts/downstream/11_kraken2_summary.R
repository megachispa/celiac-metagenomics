
# Kraken2 classification summary
# Celiac disease metagenomics project

# 1. Load sample metadata and QC results
metadata <- read.delim(
    "metadata/pilot_samples.tsv",
    stringsAsFactors = FALSE
)

qc <- read.delim(
    "results/summary/all_samples_qc_summary.tsv",
    stringsAsFactors = FALSE
)

# 2. Verify sample identifiers
stopifnot(
    nrow(metadata) == 30,
    nrow(qc) == 30,
    !anyDuplicated(metadata$run),
    !anyDuplicated(qc$Sample),
    setequal(metadata$run, qc$Sample)
)

# 3. Merge metadata and QC results
data <- merge(
    metadata, qc,
    by.x = "run",
    by.y = "Sample",
    sort = FALSE
)

# 4. Assign study groups
data$Group <- NA_character_

cd <- data$condition == "celiac disease"
cd[is.na(cd)] <- FALSE

data$Group[cd & data$timepoint == "V2"] <- "CD-V2"
data$Group[cd & data$timepoint == "V4"] <- "CD-V4"

# Selected healthy control participants
controls <- paste(
    "MARCO",
    c("001", "002", "007", "008", "010",
      "022", "023", "027", "054", "055")
)

data$Group[
    !cd &
    data$subject %in% controls &
    data$timepoint == "V2"
] <- "HC"

data$Group <- factor(
    data$Group,
    levels = c("CD-V2", "CD-V4", "HC")
)

stopifnot(
    !anyNA(data$Group),
    all(table(data$Group) == 10)
)

# Verify paired celiac samples
stopifnot(
    setequal(
        data$subject[data$Group == "CD-V2"],
        data$subject[data$Group == "CD-V4"]
    )
)

data <- data[order(data$Group, data$subject), ]

# 5. Generate classification table
classification <- data.frame(
    Sample = data$run,
    Participant = data$subject,
    Group = data$Group,
    Classified_pct = data$Classified_pct,
    Unclassified_pct = data$Unclassified_pct,
    Human_pairs = data$Human_pairs,
    Human_pct = data$Human_pct
)

write.table(
    classification,
    "results/summary/taxonomic_classification.tsv",
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

# 6. Print summary statistics
cat("\nSamples per group:\n")
print(table(data$Group))

cat("\nClassification rate (%):\n")
print(summary(data$Classified_pct))

cat("\nHuman assignments (%):\n")
print(summary(data$Human_pct))

cat("\nMean classification rate by group (%):\n")
print(
    aggregate(Classified_pct ~ Group, data, mean)
)

# 7. Plot classified and unclassified read pairs
plot_classification <- function() {

    layout(
        matrix(c(1, 2, 3, 4, 4, 4),
               nrow = 2, byrow = TRUE),
        heights = c(5, 0.7)
    )

    par(
        mar = c(4, 2, 3, 1),
        oma = c(1, 3, 1, 1)
    )

    colours <- c("#467FA5", "#D4D9DF")

    group_titles <- c(
        "CD before GFD",
        "CD after GFD",
        "Healthy controls"
    )

    for (i in seq_along(levels(data$Group))) {

        group <- levels(data$Group)[i]
        subset_data <- data[data$Group == group, ]

        values <- rbind(
            subset_data$Classified_pct,
            subset_data$Unclassified_pct
        )

        barplot(
            values,
            col = colours,
            border = NA,
            names.arg = sub(
                "MARCO ", "", subset_data$subject
            ),
            ylim = c(0, 100),
            las = 2,
            cex.names = 0.8,
            cex.main = 0.95,
            main = group_titles[i],
            axes = FALSE
        )

        axis(
            2,
            at = seq(0, 100, 20),
            las = 1,
            cex.axis = 0.8
        )

        mtext("Participant ID", side = 1, line = 3)
    }

    mtext(
        "Read pairs (%)",
        side = 2,
        outer = TRUE,
        line = 1
    )

    par(mar = c(0, 0, 0, 0))
    plot.new()

    legend(
        "center",
        legend = c("Classified", "Unclassified"),
        fill = colours,
        border = NA,
        horiz = TRUE,
        bty = "n"
    )
}

# 8. Save the figure as PDF and PNG
pdf(
    "figures/kraken2_classification.pdf",
    width = 11,
    height = 5
)

plot_classification()
dev.off()

png(
    "figures/kraken2_classification.png",
    width = 11,
    height = 5,
    units = "in",
    res = 300
)

plot_classification()
dev.off()

cat("\nClassification table and figures saved.\n")

