# Step 8. Classic GSEA enrichment plots for the strongest result.
#
# E2F targets (cell-cycle genes) is the most significant Hallmark set in both
# age comparisons, but in opposite directions: higher in P60 in the cultured
# O4+ cells, lower in P60 in the PDGFRa+ cells sorted straight from the brain.
# This script draws its enrichment plot for each comparison, side by side.
#
# How to read an enrichment plot:
#   - Genes are lined up from most higher in P60 (left) to most lower in P60
#     (right), by the DESeq2 statistic, the same ranking as script 07.
#   - Each tick under the curve is a gene of the set.
#   - The curve goes up at each gene of the set and down slightly at every other
#     gene. A peak near the left means the set is higher in P60; a dip near the
#     right means it is lower in P60. The peak or dip is the enrichment score.
#
# Run from the project folder, after script 07:
#   Rscript scripts/08_gsea_enrichment_plots.R

library(msigdbr)
library(ggplot2)
library(cowplot)
source("scripts/colors.R")   # figure colours, shared by all scripts

gene_set_name <- "HALLMARK_E2F_TARGETS"

hallmark <- msigdbr(db_species = "MM", species = "Mus musculus", collection = "MH")
set_genes <- hallmark$gene_symbol[hallmark$gs_name == gene_set_name]

comparisons <- list(
  list(name = "o4_P60_vs_P5",     title = "O4+ OPCs (cultured), P60 vs P5",
       p60_color = o4_p60_color, young_color = o4_p5_color),
  list(name = "pdgfra_P60_vs_P2", title = "PDGFR\u03b1+ OPCs (from brain), P60 vs P2",
       p60_color = pdgfra_p60_color, young_color = pdgfra_p2_color)
)

plots <- list()
for (comparison in comparisons) {

  # Rank every tested gene by its DESeq2 statistic, exactly as in script 07.
  res <- read.csv(paste0("results/tables/", comparison$name, "_all_genes.csv"))
  res <- res[!is.na(res$stat), ]
  res <- res[order(-abs(res$stat)), ]
  res <- res[!duplicated(res$gene_name), ]
  res <- res[order(-res$stat), ]           # most higher in P60 first

  # Running enrichment score: step up at each gene of the set (by its
  # statistic), step down a little at every other gene.
  in_set <- res$gene_name %in% set_genes
  up     <- ifelse(in_set, abs(res$stat) / sum(abs(res$stat[in_set])), 0)
  down   <- ifelse(in_set, 0, 1 / sum(!in_set))
  score  <- cumsum(up - down)

  curve <- data.frame(rank = seq_along(score), score = score)
  ticks <- data.frame(rank = which(in_set))

  # NES and padj from script 07, for the label.
  gsea <- read.csv(paste0("results/tables/", comparison$name, "_gsea_hallmark_all.csv"))
  row  <- gsea[gsea$pathway == gene_set_name, ]
  label <- sprintf("NES = %.2f\npadj = %.0e", row$NES, row$padj)
  color <- if (row$NES > 0) comparison$p60_color else comparison$young_color

  bottom <- min(score) - 0.12          # where the gene ticks sit
  plots[[comparison$name]] <- ggplot(curve, aes(rank, score)) +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_line(color = color, linewidth = 0.8) +
    geom_segment(data = ticks, aes(x = rank, xend = rank,
                                   y = bottom, yend = bottom + 0.08),
                 color = line_color, linewidth = 0.2) +
    # Label in the empty corner: top right for a peak, lower left for a dip.
    annotate("text", label = label, size = 3.5,
             x = if (row$NES > 0) nrow(curve) * 0.97 else nrow(curve) * 0.03,
             y = if (row$NES > 0) max(score) - 0.02 else min(score) * 0.5,
             hjust = if (row$NES > 0) 1 else 0, vjust = 1) +
    scale_x_continuous(labels = scales::comma) +
    labs(title = comparison$title,
         x = "genes, ranked from higher in P60 (left) to lower in P60 (right)",
         y = "enrichment score") +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(size = 11))
}

title <- ggdraw() + draw_label("Hallmark E2F targets (cell-cycle genes)",
                               fontface = "bold", size = 13)
figure <- plot_grid(title, plot_grid(plotlist = plots, nrow = 1),
                    ncol = 1, rel_heights = c(0.08, 1))

out <- "results/figures/gsea_e2f_targets_enrichment"
ggsave(paste0(out, ".pdf"), figure, width = 10, height = 4, device = cairo_pdf)  # cairo draws the α
ggsave(paste0(out, ".png"), figure, width = 10, height = 4, dpi = 300)
cat("Saved", out, ".pdf and .png\n")
