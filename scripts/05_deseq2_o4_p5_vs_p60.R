# Step 5. Differential expression in O4+ OPCs: adult (P60) vs neonatal (P5).
#
# Samples  GSE263808 (Dansu, Selcen et al. 2024), untreated: 3 x P5, 2 x P60
#          The same study's DMSO samples are the vehicle control for the KAT
#          and SUV420 inhibitor experiments, so they are not used here.
# Cutoffs  FDR < 0.05 and |log2FC| > 1, as in the paper
#
# The paper reports 401 genes higher and 420 lower in adult O4+ OPCs; the
# summary table puts our numbers next to these.
#
# Run from the project folder:  Rscript scripts/05_deseq2_o4_p5_vs_p60.R

library(tximport)
library(DESeq2)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts


# 1. Samples ------------------------------------------------------------------

samples <- read.delim("config/samples_rnaseq.tsv")
samples <- subset(samples, cell_type == "O4" & treatment == "untreated")
rownames(samples) <- samples$sample

# P5 is the reference, so a positive log2 fold change means higher in adult.
samples$age <- factor(samples$age, levels = c("P5", "P60"))
print(samples[, c("sample", "age")])


# 2. Read salmon counts and add transcripts up to genes ------------------------

tx2gene <- read.delim("data/reference/tx2gene.tsv")
files <- file.path("data/salmon", samples$sample, "quant.sf")
names(files) <- samples$sample

# Gibbs samples are only needed for isoform analysis, so they are skipped here.
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                dropInfReps = TRUE)


# 3. DESeq2 -------------------------------------------------------------------

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ age)

# Keep genes with at least 10 reads in at least 2 samples (the smaller group).
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
cat("Genes tested:", nrow(dds), "\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("age", "P60", "P5"), alpha = 0.05)

# Shrink fold changes (apeglm): genes with few reads get noisy, inflated
# fold changes; shrinkage pulls those toward zero and leaves well-measured
# genes almost unchanged. Shrunken values are used for the cutoffs and plots;
# p values and the GSEA ranking statistic are not affected.
shrunk <- lfcShrink(dds, coef = "age_P60_vs_P5", type = "apeglm", quiet = TRUE)
res$log2FoldChange_unshrunk <- res$log2FoldChange
res$log2FoldChange <- shrunk[rownames(res), "log2FoldChange"]


# 4. Results table ------------------------------------------------------------

res <- as.data.frame(res)
res$gene_id <- rownames(res)

# Add gene names (one row per gene from the transcript table).
genes <- unique(tx2gene[, c("gene_id", "gene_name")])
res <- merge(genes, res, by = "gene_id")
res <- res[order(res$padj), ]

res$change <- "not significant"
res$change[res$padj < 0.05 & res$log2FoldChange >  1] <- "higher in P60"
res$change[res$padj < 0.05 & res$log2FoldChange < -1] <- "lower in P60"

write.csv(res, "results/tables/o4_P60_vs_P5_all_genes.csv", row.names = FALSE)
write.csv(subset(res, change != "not significant"),
          "results/tables/o4_P60_vs_P5_significant.csv", row.names = FALSE)

# Our gene counts next to the paper's.
summary_table <- data.frame(
  analysis      = c("Dansu, Selcen et al. 2024 (mm10)",
                    "this reanalysis (mm39), unshrunken fold changes",
                    "this reanalysis (mm39), shrunken fold changes"),
  higher_in_P60 = c(401, sum(res$padj < 0.05 & res$log2FoldChange_unshrunk > 1, na.rm = TRUE),
                    sum(res$change == "higher in P60")),
  lower_in_P60  = c(420, sum(res$padj < 0.05 & res$log2FoldChange_unshrunk < -1, na.rm = TRUE),
                    sum(res$change == "lower in P60"))
)
print(summary_table)
write.csv(summary_table, "results/tables/o4_P60_vs_P5_summary.csv", row.names = FALSE)


# 5. Figures ------------------------------------------------------------------

# PCA: do samples group by age?
vsd <- vst(dds)
pca <- plotPCA(vsd, intgroup = "age", returnData = TRUE)
# Percent of the variation that PC1 and PC2 explain, for the axis labels.
pct <- round(100 * attr(pca, "percentVar"))

p <- ggplot(pca, aes(PC1, PC2, color = age)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("P5" = o4_p5_color, "P60" = o4_p60_color)) +
  labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
       title = "O4+ OPCs, P5 vs P60") +
  theme_classic()
# PDF for papers, PNG so the figure shows on GitHub.
ggsave("results/figures/o4_P60_vs_P5_pca.pdf", p, width = 5, height = 4)
ggsave("results/figures/o4_P60_vs_P5_pca.png", p, width = 5, height = 4, dpi = 300)

# Volcano plot: effect size against significance, cutoffs drawn as lines.
p <- ggplot(subset(res, !is.na(padj)), aes(log2FoldChange, -log10(padj), color = change)) +
  geom_point(size = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = line_color) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = line_color) +
  scale_color_manual(values = change_colors("P60", o4_p60_color, o4_p5_color)) +
  labs(x = "log2 fold change (P60 / P5)", y = "-log10 FDR",
       title = "O4+ OPCs, P60 vs P5") +
  theme_classic()
ggsave("results/figures/o4_P60_vs_P5_volcano.pdf", p, width = 6, height = 5)
ggsave("results/figures/o4_P60_vs_P5_volcano.png", p, width = 6, height = 5, dpi = 300)
