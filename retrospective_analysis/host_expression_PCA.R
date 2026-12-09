
library(DESeq2)
library(ggplot2)
library(pheatmap)

outdir <- "retrospective_analysis"

# Load input data
counts <- read.delim(
    file.path(outdir, "ORF_counts.tsv"),
    row.names = 1,
    check.names = FALSE
)

annotation <- read.delim(
    file.path(outdir, "ORF_categories.tsv"),
    row.names = 1
)

metadata <- read.delim(
    file.path(outdir, "sample_metadata.tsv"),
    row.names = 1
)

# Check consistency of identifiers
stopifnot(setequal(rownames(counts), rownames(annotation)))
stopifnot(setequal(colnames(counts), rownames(metadata)))

annotation <- annotation[rownames(counts), , drop = FALSE]
metadata <- metadata[colnames(counts), , drop = FALSE]

metadata$condition <- factor(
    metadata$condition,
    levels = c("uninfected", "infected")
)

# Retain exclusively plant-associated ORFs
plant_counts <- counts[
    annotation$ReferenceAssociation == "Plant_only", 
    , drop = FALSE
]

cat("Total ORFs:", nrow(counts), "\n")
cat("Exclusively plant-associated ORFs:",
    nrow(plant_counts), "\n")

# Filter low-count ORFs
# Require at least 10 counts in at least 3 samples
keep <- rowSums(plant_counts >= 10) >= 3

plant_counts_filtered <- plant_counts[keep, ]

cat("Plant-associated ORFs after filtering:",
    nrow(plant_counts_filtered), "\n")

# Construct DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
    countData = plant_counts_filtered,
    colData = metadata,
    design = ~ condition
)

# Estimate host-specific size factors
dds <- estimateSizeFactors(dds)

cat("\nDESeq2 size factors:\n")
print(sizeFactors(dds))

# Variance-stabilising transformation
vsd <- varianceStabilizingTransformation(
    dds,
    blind = TRUE
)

# Principal component analysis
# Use the 500 most variable ORFs
pcaData <- plotPCA(
    vsd,
    intgroup = "condition",
    ntop = 500,
    returnData = TRUE
)

percentVar <- round(
    100 * attr(pcaData, "percentVar"), 1
)

cat("\nPCA coordinates:\n")
print(pcaData)

cat("\nPercentage variance explained:\n")
cat("PC1:", percentVar[1], "%\n")
cat("PC2:", percentVar[2], "%\n")

# Generate PCA plot
p <- ggplot(
    pcaData,
    aes(PC1, PC2, colour = condition)
) +
    geom_point(size = 4) +
    geom_text(
        aes(label = name),
        vjust = -1,
        show.legend = FALSE
    ) +
    xlab(paste0("PC1 (", percentVar[1], "%)")) +
    ylab(paste0("PC2 (", percentVar[2], "%)")) +
    scale_colour_manual(
        values = c(
            uninfected = "#0072B2",
            infected = "#D55E00"
        )
    ) +
    scale_y_continuous(
        expand = expansion(mult = 0.15)
    ) +
    theme_classic(base_size = 13) +
    theme(
        legend.title = element_blank(),
        legend.position = "bottom"
    )

ggsave(
    file.path(outdir, "host_expression_PCA.pdf"),
    plot = p,
    width = 6,
    height = 5
)

ggsave(
    file.path(outdir, "host_expression_PCA.png"),
    plot = p,
    width = 6,
    height = 5,
    dpi = 300
)

# Sample-to-sample Pearson correlations
cor_matrix <- cor(
    assay(vsd),
    method = "pearson"
)

cat("\nSample-to-sample Pearson correlations:\n")
print(round(cor_matrix, 3))

heatmap_annotation <- metadata[, "condition", drop = FALSE]

pheatmap(
    cor_matrix,
    annotation_col = heatmap_annotation,
    annotation_row = heatmap_annotation,
    annotation_colors = list(
        condition = c(
            uninfected = "#0072B2",
            infected = "#D55E00"
        )
    ),
    display_numbers = TRUE,
    number_format = "%.3f",
    border_color = NA,
    filename = file.path(
        outdir, "host_expression_correlation.pdf"
    ),
    width = 7,
    height = 6
)

# Save numerical results
write.table(
    pcaData,
    file.path(outdir, "host_expression_PCA.tsv"),
    sep = "\t",
    quote = FALSE
)

write.table(
    cor_matrix,
    file.path(outdir, "host_expression_correlation.tsv"),
    sep = "\t",
    quote = FALSE
)

write.table(
    counts(dds, normalized = TRUE),
    file.path(outdir, "host_normalised_counts.tsv"),
    sep = "\t",
    quote = FALSE
)

saveRDS(
    dds,
    file.path(outdir, "host_dds.rds")
)

saveRDS(
    vsd,
    file.path(outdir, "host_vsd.rds")
)

capture.output(
    sessionInfo(),
    file = file.path(outdir, "R_sessionInfo.txt")
)

