
library(DESeq2)
library(ggplot2)

outdir <- "retrospective_analysis"

# Load the DESeq2 object generated during PCA
dds <- readRDS(
    file.path(outdir, "host_dds.rds")
)

cat("Number of ORFs:", nrow(dds), "\n")
cat("Number of samples:", ncol(dds), "\n")

cat("\nExperimental design:\n")
print(colData(dds))

# Perform differential expression analysis
dds <- DESeq(dds)

# Explicitly specify direction of comparison
res <- results(
    dds,
    contrast = c(
        "condition",
        "infected",
        "uninfected"
    ),
    alpha = 0.01
)

cat("\nDESeq2 results summary:\n")
summary(res, alpha = 0.01)

# Convert results to data frame
res_df <- as.data.frame(res)
res_df$orfID <- rownames(res_df)

res_df <- res_df[, c(
    "orfID",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
)]

# Sort by adjusted P-value
res_df <- res_df[
    order(res_df$padj, na.last = TRUE),
]

# Identify significant ORFs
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
cat("\nDIFFERENTIAL EXPRESSION SUMMARY\n")

cat("Input ORFs:",
    nrow(res_df), "\n")

cat("ORFs with non-NA P-values:",
    sum(!is.na(res_df$pvalue)), "\n")

cat("ORFs with non-NA adjusted P-values:",
    sum(!is.na(res_df$padj)), "\n")

cat("Significant ORFs:",
    nrow(sig), "\n")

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

cat("\nTop 20 significant ORFs:\n")
print(head(sig, 20), row.names = FALSE)

# Save complete results and significant subsets

write.table(
    res_df,
    file.path(outdir, "host_DGE_all.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    sig,
    file.path(outdir, "host_DGE_significant.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    higher,
    file.path(outdir, "host_DGE_higher.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    lower,
    file.path(outdir, "host_DGE_lower.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Save fitted DESeq2 object
saveRDS(
    dds,
    file.path(outdir, "host_DGE_dds.rds")
)

# Preliminary MA plot
pdf(
    file.path(outdir, "host_DGE_MA.pdf"),
    width = 7,
    height = 5
)

plotMA(res, alpha = 0.01)

dev.off()

# Preliminary volcano plot

res_df$Significance <- "Not significant"

res_df$Significance[
    res_df$orfID %in% higher$orfID
] <- "Higher in infected"

res_df$Significance[
    res_df$orfID %in% lower$orfID
] <- "Lower in infected"

plot_df <- subset(
    res_df,
    !is.na(padj)
)

p <- ggplot(
    plot_df,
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
    file.path(outdir, "host_DGE_volcano.pdf"),
    plot = p,
    width = 7,
    height = 5
)

capture.output(
    sessionInfo(),
    file = file.path(
        outdir,
        "host_DGE_sessionInfo.txt"
    )
)

cat("\nAnalysis completed.\n")

