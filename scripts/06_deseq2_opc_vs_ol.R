# Step 6. Differential expression: oligodendrocytes (OLs) vs OPCs, at each age.
#
# Each comparison stays within one study, so cell type is not mixed up with
# batch (unlike the PDGFRa+ age comparison in script 04).
#
#   neonatal  GSE66047 (Moyon et al. 2016)
#             3 x PDGFRa+ OPCs, P2   vs  3 x Plp1-GFP+ OLs, P18
#   adult     GSE122446 (Moyon et al. 2021, TET1 study)
#             3 x PDGFRa+ OPCs, P60  vs  3 x Plp1-GFP+ pre-myelinating OLs, P60
#
# Cutoffs  FDR < 0.05 and |log2FC| > 1 (no paper reference for these comparisons)
#
# Why      Shows which genes change as OPCs become OLs, in young and in adult
#          brain. It also tests the P60 OPC samples: in script 04 they had
#          little Pdgfra and Cspg4 and high Plp1. If they are true OPCs, OPC
#          markers should still be clearly higher in them than in P60 OLs.
#          Script 09 puts all four groups together.
#
# Run from the project folder:  Rscript scripts/06_deseq2_opc_vs_ol.R

library(tximport)
library(DESeq2)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts

comparisons <- list(
  list(name = "neonatal_OL_vs_OPC", dataset = "GSE66047",  ol_type = "OL",
       title = "Neonatal: P18 OLs vs P2 OPCs",
       opc_color = pdgfra_p2_color, ol_color = ol_p18_color),
  list(name = "adult_OL_vs_OPC",    dataset = "GSE122446", ol_type = "preOL",
       title = "Adult: P60 OLs vs P60 OPCs",
       opc_color = pdgfra_p60_color, ol_color = preol_p60_color)
)

tx2gene <- read.delim("data/reference/tx2gene.tsv")
genes   <- unique(tx2gene[, c("gene_id", "gene_name")])   # one row per gene

for (comparison in comparisons) {

  # 1. Samples ----------------------------------------------------------------

  samples <- read.delim("config/samples_rnaseq.tsv")
  samples <- subset(samples, dataset == comparison$dataset & genotype == "WT" &
                      cell_type %in% c("PDGFRa", comparison$ol_type))
  rownames(samples) <- samples$sample

  # OPCs are the reference, so a positive log2 fold change means higher in OLs.
  samples$cell <- factor(ifelse(samples$cell_type == "PDGFRa", "OPC", "OL"),
                         levels = c("OPC", "OL"))
  print(samples[, c("sample", "cell_type", "age")])


  # 2. Read salmon counts and add transcripts up to genes ----------------------

  files <- file.path("data/salmon", samples$sample, "quant.sf")
  names(files) <- samples$sample

  # Gibbs samples are only needed for isoform analysis, so they are skipped here.
  txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                  dropInfReps = TRUE)


  # 3. DESeq2 -----------------------------------------------------------------

  dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ cell)

  # Keep genes with at least 10 reads in at least 3 samples (one full group).
  keep <- rowSums(counts(dds) >= 10) >= 3
  dds <- dds[keep, ]
  cat(comparison$name, "- genes tested:", nrow(dds), "\n")

  dds <- DESeq(dds)
  res <- results(dds, contrast = c("cell", "OL", "OPC"), alpha = 0.05)

  # Shrink fold changes (apeglm): genes with few reads get noisy, inflated
  # fold changes; shrinkage pulls those toward zero and leaves well-measured
  # genes almost unchanged. Shrunken values are used for the cutoffs and plots;
  # p values and the GSEA ranking statistic are not affected.
  shrunk <- lfcShrink(dds, coef = "cell_OL_vs_OPC", type = "apeglm", quiet = TRUE)
  res$log2FoldChange_unshrunk <- res$log2FoldChange
  res$log2FoldChange <- shrunk[rownames(res), "log2FoldChange"]


  # 4. Results table ----------------------------------------------------------

  res <- as.data.frame(res)
  res$gene_id <- rownames(res)
  res <- merge(genes, res, by = "gene_id")
  res <- res[order(res$padj), ]

  res$change <- "not significant"
  res$change[res$padj < 0.05 & res$log2FoldChange >  1] <- "higher in OLs"
  res$change[res$padj < 0.05 & res$log2FoldChange < -1] <- "lower in OLs"
  print(table(res$change))

  out <- paste0("results/tables/", comparison$name)
  write.csv(res, paste0(out, "_all_genes.csv"), row.names = FALSE)
  write.csv(subset(res, change != "not significant"),
            paste0(out, "_significant.csv"), row.names = FALSE)


  # 5. Cell-type markers ------------------------------------------------------
  # Expression (TPM) of OPC, oligodendrocyte and other brain cell markers in
  # each sample. Same genes as in script 04, so the tables can be read together.

  markers <- c("Pdgfra", "Cspg4", "Olig2", "Sox10", "Plp1", "Mbp", "Gfap", "Snap25", "Cx3cr1")
  marker_ids <- genes$gene_id[match(markers, genes$gene_name)]
  marker_table <- data.frame(gene_name = markers, round(txi$abundance[marker_ids, ], 1),
                             check.names = FALSE)
  print(marker_table, row.names = FALSE)
  write.csv(marker_table, paste0(out, "_markers.csv"), row.names = FALSE)


  # 6. Figures ----------------------------------------------------------------

  # PCA: do OPCs and OLs separate?
  vsd <- vst(dds)
  pca <- plotPCA(vsd, intgroup = "cell", returnData = TRUE)
  # Percent of the variation that PC1 and PC2 explain, for the axis labels.
  pct <- round(100 * attr(pca, "percentVar"))

  fig <- paste0("results/figures/", comparison$name)
  p <- ggplot(pca, aes(PC1, PC2, color = cell)) +
    geom_point(size = 3) +
    scale_color_manual(values = c("OPC" = comparison$opc_color, "OL" = comparison$ol_color)) +
    labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
         color = "cell type", title = comparison$title) +
    theme_classic()
  # PDF for papers, PNG so the figure shows on GitHub.
  ggsave(paste0(fig, "_pca.pdf"), p, width = 5.5, height = 4)
  ggsave(paste0(fig, "_pca.png"), p, width = 5.5, height = 4, dpi = 300)

  # Volcano plot: effect size against significance, cutoffs drawn as lines.
  p <- ggplot(subset(res, !is.na(padj)), aes(log2FoldChange, -log10(padj), color = change)) +
    geom_point(size = 0.6) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = line_color) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = line_color) +
    scale_color_manual(values = change_colors("OLs", comparison$ol_color, comparison$opc_color)) +
    labs(x = "log2 fold change (OL / OPC)", y = "-log10 FDR", title = comparison$title) +
    theme_classic()
  ggsave(paste0(fig, "_volcano.pdf"), p, width = 6, height = 5)
  ggsave(paste0(fig, "_volcano.png"), p, width = 6, height = 5, dpi = 300)
}
