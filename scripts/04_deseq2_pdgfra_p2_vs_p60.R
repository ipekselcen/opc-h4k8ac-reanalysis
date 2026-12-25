# Step 4. Differential expression in PDGFRa+ OPCs: adult (P60) vs neonatal (P2).
#
# Samples  3 x P2  (GSE66047, Moyon et al. 2016)
#          3 x P60 (GSE122446, Moyon et al. 2021, TET1 study)
#          untreated OPCs sorted from mouse brain
# Cutoffs  FDR < 0.01 and |log2FC| > 1, as in Dansu, Selcen et al. 2024
#
# The paper reports 2,747 genes higher and 4,366 lower in adult PDGFRa+ OPCs;
# the summary table puts our numbers next to these.
#
# Caution  P2 and P60 were made in different studies: different library kit
#          (Ultra-Low vs TruSeq), read length (51 vs 101 bp) and sequencer.
#          Age and batch are the same split, so no model can tell them apart.
#          The P60 samples also show very low Pdgfra and Cspg4 and high Plp1
#          (see the marker table). Some differences below may be technical
#          or reflect cell composition, not only age.
#
# Run from the project folder:  Rscript scripts/04_deseq2_pdgfra_p2_vs_p60.R

library(tximport)
library(DESeq2)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts


# 1. Samples ------------------------------------------------------------------

samples <- read.delim("config/samples_rnaseq.tsv")
samples <- subset(samples, cell_type == "PDGFRa" & genotype == "WT" & age %in% c("P2", "P60"))
rownames(samples) <- samples$sample

# P2 is the reference, so a positive log2 fold change means higher in adult.
samples$age <- factor(samples$age, levels = c("P2", "P60"))
print(samples[, c("sample", "dataset", "age", "read_length")])


# 2. Read salmon counts and add transcripts up to genes ------------------------

tx2gene <- read.delim("data/reference/tx2gene.tsv")
files <- file.path("data/salmon", samples$sample, "quant.sf")
names(files) <- samples$sample

# Gibbs samples are only needed for isoform analysis, so they are skipped here.
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                dropInfReps = TRUE)


# 3. DESeq2 -------------------------------------------------------------------

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ age)

# Keep genes with at least 10 reads in at least 3 samples (one full group).
# Genes this low carry no information and only add to multiple testing.
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("Genes tested:", nrow(dds), "\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("age", "P60", "P2"), alpha = 0.01)

# Shrink fold changes (apeglm): genes with few reads get noisy, inflated
# fold changes; shrinkage pulls those toward zero and leaves well-measured
# genes almost unchanged. Shrunken values are used for the cutoffs and plots;
# p values and the GSEA ranking statistic are not affected.
shrunk <- lfcShrink(dds, coef = "age_P60_vs_P2", type = "apeglm", quiet = TRUE)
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
res$change[res$padj < 0.01 & res$log2FoldChange >  1] <- "higher in P60"
res$change[res$padj < 0.01 & res$log2FoldChange < -1] <- "lower in P60"
print(table(res$change))

write.csv(res, "results/tables/pdgfra_P60_vs_P2_all_genes.csv", row.names = FALSE)
write.csv(subset(res, change != "not significant"),
          "results/tables/pdgfra_P60_vs_P2_significant.csv", row.names = FALSE)

# Our gene counts next to the paper's (Results: 2,747 higher, 4,366 lower).
summary_table <- data.frame(
  analysis      = c("Dansu, Selcen et al. 2024 (mm10)",
                    "this reanalysis (mm39), unshrunken fold changes",
                    "this reanalysis (mm39), shrunken fold changes"),
  higher_in_P60 = c(2747, sum(res$padj < 0.01 & res$log2FoldChange_unshrunk > 1, na.rm = TRUE),
                    sum(res$change == "higher in P60")),
  lower_in_P60  = c(4366, sum(res$padj < 0.01 & res$log2FoldChange_unshrunk < -1, na.rm = TRUE),
                    sum(res$change == "lower in P60"))
)
print(summary_table)
write.csv(summary_table, "results/tables/pdgfra_P60_vs_P2_summary.csv", row.names = FALSE)


# 5. Cell-type markers --------------------------------------------------------
# Expression (TPM) of OPC, oligodendrocyte and other brain cell markers in each
# sample, to check what the sorted cells contain.

markers <- c("Pdgfra", "Cspg4", "Olig2", "Sox10", "Plp1", "Mbp", "Gfap", "Snap25", "Cx3cr1")
# Look up the gene ID of each marker name, in the same order as markers.
marker_ids <- genes$gene_id[match(markers, genes$gene_name)]
marker_table <- data.frame(gene_name = markers, round(txi$abundance[marker_ids, ], 1),
                           check.names = FALSE)
print(marker_table, row.names = FALSE)
write.csv(marker_table, "results/tables/pdgfra_P60_vs_P2_markers.csv", row.names = FALSE)


# 6. Figures ------------------------------------------------------------------

# PCA: do samples group by age? (Here age and study are the same split.)
vsd <- vst(dds)
pca <- plotPCA(vsd, intgroup = "age", returnData = TRUE)
# Percent of the variation that PC1 and PC2 explain, for the axis labels.
pct <- round(100 * attr(pca, "percentVar"))

p <- ggplot(pca, aes(PC1, PC2, color = age)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("P2" = pdgfra_p2_color, "P60" = pdgfra_p60_color)) +
  labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
       title = "PDGFRa+ OPCs, P2 vs P60") +
  theme_classic()
# PDF for papers, PNG so the figure shows on GitHub.
ggsave("results/figures/pdgfra_P60_vs_P2_pca.pdf", p, width = 5, height = 4)
ggsave("results/figures/pdgfra_P60_vs_P2_pca.png", p, width = 5, height = 4, dpi = 300)

# Volcano plot: effect size against significance, cutoffs drawn as lines.
p <- ggplot(subset(res, !is.na(padj)), aes(log2FoldChange, -log10(padj), color = change)) +
  geom_point(size = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = line_color) +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = line_color) +
  scale_color_manual(values = change_colors("P60", pdgfra_p60_color, pdgfra_p2_color)) +
  labs(x = "log2 fold change (P60 / P2)", y = "-log10 FDR",
       title = "PDGFRa+ OPCs, P60 vs P2") +
  theme_classic()
ggsave("results/figures/pdgfra_P60_vs_P2_volcano.pdf", p, width = 6, height = 5)
ggsave("results/figures/pdgfra_P60_vs_P2_volcano.png", p, width = 6, height = 5, dpi = 300)
