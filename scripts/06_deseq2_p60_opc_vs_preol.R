# Step 6. Differential expression at P60: pre-myelinating OLs vs OPCs.
#
# Samples  GSE122446 (Moyon et al. 2021, TET1 study), same study and batch
#          3 x PDGFRa+ OPCs (the P60 samples used in script 04)
#          3 x pre-myelinating OLs, sorted from Plp1-GFP mice
# Cutoffs  FDR < 0.05 and |log2FC| > 1 (no paper reference for this comparison)
#
# Why      Shows which genes change as adult OPCs start to differentiate.
#          It also tests the P60 OPC samples: in script 04 they had little
#          Pdgfra and Cspg4 and high Plp1. If they are true OPCs, OPC markers
#          should still be clearly higher in them than in pre-myelinating OLs.
#
# Run from the project folder:  Rscript scripts/06_deseq2_p60_opc_vs_preol.R

library(tximport)
library(DESeq2)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)


# 1. Samples ------------------------------------------------------------------

samples <- read.delim("config/samples_rnaseq.tsv")
samples <- subset(samples, dataset == "GSE122446" & cell_type %in% c("PDGFRa", "preOL"))
rownames(samples) <- samples$sample

# OPCs are the reference, so a positive log2 fold change means higher in preOLs.
samples$cell_type <- factor(samples$cell_type, levels = c("PDGFRa", "preOL"))
print(samples[, c("sample", "cell_type", "age")])


# 2. Read salmon counts and add transcripts up to genes ------------------------

tx2gene <- read.delim("data/reference/tx2gene.tsv")
files <- file.path("data/salmon", samples$sample, "quant.sf")
names(files) <- samples$sample

# Gibbs samples are only needed for isoform analysis, so they are skipped here.
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                dropInfReps = TRUE)


# 3. DESeq2 -------------------------------------------------------------------

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ cell_type)

# Keep genes with at least 10 reads in at least 3 samples (one full group).
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("Genes tested:", nrow(dds), "\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("cell_type", "preOL", "PDGFRa"), alpha = 0.05)


# 4. Results table ------------------------------------------------------------

res <- as.data.frame(res)
res$gene_id <- rownames(res)

# Add gene names (one row per gene from the transcript table).
genes <- unique(tx2gene[, c("gene_id", "gene_name")])
res <- merge(genes, res, by = "gene_id")
res <- res[order(res$padj), ]

res$change <- "not significant"
res$change[res$padj < 0.05 & res$log2FoldChange >  1] <- "higher in preOL"
res$change[res$padj < 0.05 & res$log2FoldChange < -1] <- "lower in preOL"
print(table(res$change))

write.csv(res, "results/tables/p60_preOL_vs_OPC_all_genes.csv", row.names = FALSE)
write.csv(subset(res, change != "not significant"),
          "results/tables/p60_preOL_vs_OPC_significant.csv", row.names = FALSE)


# 5. Cell-type markers --------------------------------------------------------
# Expression (TPM) of OPC, oligodendrocyte and other brain cell markers in each
# sample. Same genes as in script 04, so the two tables can be read together.

markers <- c("Pdgfra", "Cspg4", "Olig2", "Sox10", "Plp1", "Mbp", "Gfap", "Snap25", "Cx3cr1")
marker_ids <- genes$gene_id[match(markers, genes$gene_name)]
marker_table <- data.frame(gene_name = markers, round(txi$abundance[marker_ids, ], 1),
                           check.names = FALSE)
print(marker_table, row.names = FALSE)
write.csv(marker_table, "results/tables/p60_preOL_vs_OPC_markers.csv", row.names = FALSE)


# 6. Figures ------------------------------------------------------------------

# PCA: do OPCs and pre-myelinating OLs separate?
vsd <- vst(dds)
pca <- plotPCA(vsd, intgroup = "cell_type", returnData = TRUE)
pct <- round(100 * attr(pca, "percentVar"))

p <- ggplot(pca, aes(PC1, PC2, color = cell_type)) +
  geom_point(size = 3) +
  scale_color_manual(values = cell_colors, labels = c("PDGFRa+ OPC", "pre-myelinating OL")) +
  labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
       color = "cell type", title = "P60: OPCs vs pre-myelinating OLs") +
  theme_classic()
# PDF for papers, PNG so the figure shows on GitHub.
ggsave("results/figures/p60_preOL_vs_OPC_pca.pdf", p, width = 5.5, height = 4)
ggsave("results/figures/p60_preOL_vs_OPC_pca.png", p, width = 5.5, height = 4, dpi = 300)

# Volcano plot: effect size against significance, cutoffs drawn as lines.
p <- ggplot(subset(res, !is.na(padj)), aes(log2FoldChange, -log10(padj), color = change)) +
  geom_point(size = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = line_color) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = line_color) +
  scale_color_manual(values = cell_change_colors) +
  labs(x = "log2 fold change (preOL / OPC)", y = "-log10 FDR",
       title = "P60: pre-myelinating OLs vs OPCs") +
  theme_classic()
ggsave("results/figures/p60_preOL_vs_OPC_volcano.pdf", p, width = 6, height = 5)
ggsave("results/figures/p60_preOL_vs_OPC_volcano.png", p, width = 6, height = 5, dpi = 300)

writeLines(capture.output(sessionInfo()), "results/tables/p60_preOL_vs_OPC_sessionInfo.txt")
