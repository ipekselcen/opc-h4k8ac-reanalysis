# Step 7. Gene set enrichment analysis (GSEA) for the two age comparisons.
#
# Differential expression (scripts 04 and 05) asks which single genes change.
# GSEA asks whether groups of genes that work together (a pathway or process)
# move up or down together, even when each gene changes only a little. It uses
# every tested gene, ranked from most higher in P60 to most lower in P60, and
# not only the significant ones.
#
# Ranking    DESeq2's Wald statistic ("stat" column): the fold change divided by
#            its uncertainty. Positive means higher in P60.
# Gene sets  MSigDB mouse collections, from the msigdbr package:
#            Hallmark (50 well-defined processes) and GO Biological Process.
#            Sets with fewer than 15 or more than 500 of our genes are skipped,
#            the usual GSEA limits.
# Cutoff     adjusted p value (padj) < 0.05
#
# NES (normalized enrichment score): above 0 means the set is higher in P60,
# below 0 means it is lower in P60 (higher in the neonatal OPCs).
#
# Caution    In the PDGFRa+ comparison, age and study are the same split
#            (see script 04), so pathway differences there may be technical.
#
# Run from the project folder, after scripts 04 and 05:
#   Rscript scripts/07_gsea_age.R

library(fgsea)
library(msigdbr)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts


# 1. Gene sets ----------------------------------------------------------------

hallmark <- msigdbr(db_species = "MM", species = "Mus musculus", collection = "MH")
go_bp    <- msigdbr(db_species = "MM", species = "Mus musculus", collection = "M5",
                    subcollection = "GO:BP")

# fgsea needs a list with one entry per gene set, holding its gene names.
gene_sets <- list(
  hallmark = split(hallmark$gene_symbol, hallmark$gs_name),
  go_bp    = split(go_bp$gene_symbol, go_bp$gs_name)
)


# 2. GSEA for each comparison and each gene set collection ---------------------

comparisons <- c("pdgfra_P60_vs_P2", "o4_P60_vs_P5")

# Bar colours: each age group keeps its own colour (scripts/colors.R).
group_change_colors <- list(
  pdgfra_P60_vs_P2 = change_colors("P60", pdgfra_p60_color, pdgfra_p2_color),
  o4_P60_vs_P5     = change_colors("P60", o4_p60_color, o4_p5_color)
)

for (comparison in comparisons) {

  # Rank every tested gene by its DESeq2 statistic.
  res <- read.csv(paste0("results/tables/", comparison, "_all_genes.csv"))
  res <- res[!is.na(res$stat), ]
  # A few gene names belong to more than one gene ID; keep the strongest one.
  res <- res[order(-abs(res$stat)), ]
  res <- res[!duplicated(res$gene_name), ]
  ranks <- res$stat
  names(ranks) <- res$gene_name

  for (collection in names(gene_sets)) {

    # fgsea estimates p values from random reshuffles; a fixed seed gives the
    # same numbers every time the script runs.
    set.seed(1)
    gsea <- fgsea(gene_sets[[collection]], ranks, minSize = 15, maxSize = 500)
    gsea <- as.data.frame(gsea)
    gsea <- gsea[order(gsea$padj), ]

    # leadingEdge lists the genes that drive each result; join them into one
    # text field so the table can be saved as CSV.
    gsea$leadingEdge <- sapply(gsea$leadingEdge, paste, collapse = ";")

    # Readable names: "HALLMARK_MYC_TARGETS_V1" -> "myc targets v1"
    gsea$name <- sub("^HALLMARK_|^GOBP_", "", gsea$pathway)
    gsea$name <- tolower(gsub("_", " ", gsea$name))

    gsea$direction <- ifelse(gsea$NES > 0, "higher in P60", "lower in P60")
    significant <- subset(gsea, padj < 0.05)
    cat(comparison, collection, ":", nrow(significant), "of", nrow(gsea),
        "gene sets significant\n")

    out <- paste0("results/tables/", comparison, "_gsea_", collection)
    write.csv(gsea, paste0(out, "_all.csv"), row.names = FALSE)
    write.csv(significant, paste0(out, "_significant.csv"), row.names = FALSE)

    # 3. Figure: significant gene sets, ordered by NES. GO has hundreds, so
    #    show only the 15 strongest in each direction.
    if (nrow(significant) == 0) next
    if (collection == "go_bp") {
      up   <- head(significant[order(-significant$NES), ], 15)
      down <- head(significant[order(significant$NES), ], 15)
      significant <- rbind(subset(up, NES > 0), subset(down, NES < 0))
    }
    significant$name <- factor(significant$name, levels = significant$name[order(significant$NES)])

    p <- ggplot(significant, aes(NES, name, fill = direction)) +
      geom_col() +
      geom_vline(xintercept = 0, color = line_color) +
      scale_fill_manual(values = group_change_colors[[comparison]]) +
      labs(x = "normalized enrichment score (NES)", y = NULL, fill = NULL,
           title = paste(comparison, collection, "(padj < 0.05)")) +
      theme_classic()
    height <- 1.5 + 0.2 * nrow(significant)
    ggsave(paste0("results/figures/", comparison, "_gsea_", collection, ".pdf"), p,
           width = 8, height = height)
    ggsave(paste0("results/figures/", comparison, "_gsea_", collection, ".png"), p,
           width = 8, height = height, dpi = 300)
  }
}
