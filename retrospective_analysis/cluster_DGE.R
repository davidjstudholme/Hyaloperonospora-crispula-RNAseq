
library(DESeq2)
library(ggplot2)

outdir <- "retrospective_analysis"

# Load aggregated count matrix
cluster_counts <- read.delim(
    file.path(outdir, "cluster_counts.tsv"),
    row.names = 1,
    check.names = FALSE
)

# Load cluster annotations
annotation <- read.delim(
    file.path(outdir, "cluster_annotations.tsv"),
    row.names = 1
)

# Load sample metadata
metadata <- read.delim(
    file.path(outdir, "sample_metadata.tsv"),
    row.names = 1
)

# Validate identifiers
stopifnot(
    setequal(
        rownames(cluster_counts),
        rownames(annotation)
    )
)

stopifnot(
    setequal(
        colnames(cluster_counts),
        rownames(metadata)
    )
)

annotation <- annotation[
    rownames(cluster_counts), , drop = FALSE
]

metadata <- metadata[
    colnames(cluster_counts), , drop = FALSE
]

metadata$condition <- factor(
    metadata$condition,
    levels = c("uninfected", "infected")
)

# Select exclusively plant-associated clusters
plant_counts <- cluster_counts[
    annotation$ReferenceAssociation == "Plant_only",
    , drop = FALSE
]

cat("Total clusters:", nrow(cluster_counts), "\n")

cat("Exclusively plant-associated clusters:",
    nrow(plant_counts), "\n")

# Filter low-count clusters
keep <- rowSums(plant_counts >= 10) >= 3

plant_counts_filtered <- plant_counts[
    keep, , drop = FALSE
]

cat("Plant-associated clusters after filtering:",
    nrow(plant_counts_filtered), "\n")

# Construct DESeq2 object
dds <- DESeqDataSetFromMatrix(
    countData = plant_counts_filtered,
    colData = metadata,
    design = ~ condition
)

# Estimate cluster-level size factors
dds <- estimateSizeFactors(dds)

cat("\nCLUSTER-LEVEL SIZE FACTORS\n")
print(sizeFactors(dds))

# Differential expression analysis
dds <- DESeq(dds)

res <- results(
    dds,
    contrast = c(
        "condition",
        "infected",
        "uninfected"
    ),
    alpha = 0.01
)

cat("\nDESeq2 RESULTS SUMMARY\n")
summary(res, alpha = 0.01)

# Construct results table
res_df <- as.data.frame(res)

res_df$clusterID <- rownames(res_df)

res_df$NumberOfORFs <- annotation[
    res_df$clusterID, "NumberOfORFs"
]

res_df$Members <- annotation[
    res_df$clusterID, "Members"
]

res_df <- res_df[, c(
    "clusterID",
    "NumberOfORFs",
    "Members",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
)]

res_df <- res_df[
    order(res_df$padj, na.last = TRUE),
]

# Identify significant clusters
sig <- subset(
    res_df,
    !is.na(padj) & padj < 0.01
)

higher <- subset(
    sig,
    log2FoldChange > 0
)

lower <- subset(
    sig,
    log2FoldChange < 0
)

# Summarise results
cat("\nCLUSTER DIFFERENTIAL EXPRESSION SUMMARY\n")

cat("Input clusters:", nrow(res_df), "\n")

cat("Clusters with valid P-values:",
    sum(!is.na(res_df$pvalue)), "\n")

cat("Clusters with valid adjusted P-values:",
    sum(!is.na(res_df$padj)), "\n")

cat("Significant clusters:", nrow(sig), "\n")

cat("Higher expression in infected samples:",
    nrow(higher), "\n")

cat("Lower expression in infected samples:",
    nrow(lower), "\n")

cat("Significant with >= 2-fold higher expression:",
    sum(sig$log2FoldChange >= 1), "\n")

cat("Significant with >= 2-fold lower expression:",
    sum(sig$log2FoldChange <= -1), "\n")

cat("Significant with >= 4-fold higher expression:",
    sum(sig$log2FoldChange >= 2), "\n")

cat("Significant with >= 4-fold lower expression:",
    sum(sig$log2FoldChange <= -2), "\n")

cat("ORFs represented by significant clusters:",
    sum(sig$NumberOfORFs), "\n")

cat("Significant singleton clusters:",
    sum(sig$NumberOfORFs == 1), "\n")

cat("Significant multi-ORF clusters:",
    sum(sig$NumberOfORFs > 1), "\n")

# Examine psbA example
cat("\nPSBA CLUSTER\n")

print(
    subset(
        res_df,
        clusterID == "ORF_11152"
    ),
    row.names = FALSE
)

cat("\nPSBA NORMALISED COUNTS\n")

print(
    counts(dds, normalized = TRUE)[
        "ORF_11152", , drop = FALSE
    ]
)

# Print top significant clusters
cat("\nTOP 20 SIGNIFICANT CLUSTERS\n")
print(head(sig, 20), row.names = FALSE)

# Save results
write_results <- function(x, filename) {
    write.table(
        x,
        file.path(outdir, filename),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

write_results(res_df, "cluster_DGE_all.tsv")
write_results(sig, "cluster_DGE_significant.tsv")
write_results(higher, "cluster_DGE_higher.tsv")
write_results(lower, "cluster_DGE_lower.tsv")

saveRDS(
    dds,
    file.path(outdir, "cluster_DGE_dds.rds")
)

# Save preliminary MA plot
pdf(
    file.path(outdir, "cluster_DGE_MA.pdf"),
    width = 7,
    height = 5
)

plotMA(res, alpha = 0.01)

dev.off()

# Preliminary volcano plot
res_df$Significance <- "Not significant"

res_df$Significance[
    res_df$clusterID %in% higher$clusterID
] <- "Higher in infected"

res_df$Significance[
    res_df$clusterID %in% lower$clusterID
] <- "Lower in infected"

p <- ggplot(
    subset(res_df, !is.na(padj)),
    aes(
        log2FoldChange,
        -log10(pmax(padj, .Machine$double.xmin)),
        colour = Significance
    )
) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_hline(
        yintercept = -log10(0.01),
        linetype = "dashed"
    ) +
    geom_vline(
        xintercept = 0,
        colour = "grey60"
    ) +
    scale_colour_manual(values = c(
        "Higher in infected" = "#D55E00",
        "Lower in infected" = "#0072B2",
        "Not significant" = "grey75"
    )) +
    labs(
        x = "Log2 fold change (infected / uninfected)",
        y = "-Log10 adjusted P-value",
        colour = NULL
    ) +
    theme_classic() +
    theme(legend.position = "bottom")

ggsave(
    file.path(outdir, "cluster_DGE_volcano.pdf"),
    plot = p,
    width = 7,
    height = 5
)

capture.output(
    sessionInfo(),
    file = file.path(
        outdir,
        "cluster_DGE_sessionInfo.txt"
    )
)

cat("\nCluster-level analysis completed.\n")

