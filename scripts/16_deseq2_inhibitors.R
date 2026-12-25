# Step 16. KAT and SUV420 inhibitors in O4+ OPCs, at P5 and P60.
#
# Samples  GSE263808 (Dansu, Selcen et al. 2024), O4+ OPCs sorted and cultured:
#            P5:  5 x DMSO, 5 x KATi, 5 x SUV420i
#            P60: 4 x DMSO, 4 x KATi, 4 x SUV420i
#          KATi lowers histone acetylation (including H4K8ac); SUV420i blocks
#          the enzymes that make H4K20 methylation. DMSO is the vehicle control.
# Cutoffs  FDR < 0.05 and |log2FC| > 0.5, as in the paper for the inhibitors
#
# Questions
#   1. Which genes does each inhibitor change, at each age? (vs DMSO, same age)
#   2. Which Hallmark processes shift? (GSEA, as in step 7)
#   3. Does KATi push adult cells back toward the neonatal state? For the genes
#      that differ with age (untreated P60 vs P5, step 5), compare their change
#      with age to their change with KATi in P60 cells. A negative correlation
#      would mean KATi reverses part of the adult program.
#
# Run from the project folder, after steps 3 and 5:
#   Rscript scripts/16_deseq2_inhibitors.R

library(tximport)
library(DESeq2)
library(fgsea)
library(msigdbr)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts

fdr_cutoff <- 0.05
lfc_cutoff <- 0.5

tx2gene <- read.delim("data/reference/tx2gene.tsv")
genes   <- unique(tx2gene[, c("gene_id", "gene_name")])

hallmark <- msigdbr(db_species = "MM", species = "Mus musculus", collection = "MH")
hallmark <- split(hallmark$gene_symbol, hallmark$gs_name)


# 1. One DESeq2 model per age: DMSO, KATi and SUV420i ---------------------------

all_samples <- read.delim("config/samples_rnaseq.tsv")
results_list <- list()

for (age in c("P5", "P60")) {

  samples <- subset(all_samples, cell_type == "O4" & all_samples$age == age &
                      treatment %in% c("DMSO", "KATi", "SUV420i"))
  rownames(samples) <- samples$sample
  # DMSO is the reference, so a positive log2 fold change means higher with the inhibitor.
  samples$treatment <- factor(samples$treatment, levels = c("DMSO", "KATi", "SUV420i"))
  print(table(samples$treatment))

  files <- setNames(file.path("data/salmon", samples$sample, "quant.sf"), samples$sample)
  txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                  dropInfReps = TRUE)

  dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ treatment)
  # At least 10 reads in at least 4 samples (the smallest group).
  dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
  dds <- DESeq(dds)

  # PCA: do the inhibitors separate from DMSO?
  pca <- plotPCA(vst(dds), intgroup = "treatment", returnData = TRUE)
  pct <- round(100 * attr(pca, "percentVar"))
  p <- ggplot(pca, aes(PC1, PC2, color = treatment)) +
    geom_point(size = 3) +
    scale_color_manual(values = treatment_colors) +
    labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
         title = paste0("O4+ OPCs, ", age, ": inhibitors vs DMSO")) +
    theme_classic()
  ggsave(paste0("results/figures/inhibitors_", age, "_pca.pdf"), p, width = 5.5, height = 4)
  ggsave(paste0("results/figures/inhibitors_", age, "_pca.png"), p, width = 5.5, height = 4, dpi = 300)

  for (drug in c("KATi", "SUV420i")) {
    name <- paste0("o4_", age, "_", drug, "_vs_DMSO")
    res <- as.data.frame(results(dds, contrast = c("treatment", drug, "DMSO"), alpha = fdr_cutoff))
    # Shrunken fold changes (apeglm) for cutoffs and plots, as in steps 4-6.
    shrunk <- lfcShrink(dds, coef = paste0("treatment_", drug, "_vs_DMSO"), type = "apeglm", quiet = TRUE)
    res$log2FoldChange_unshrunk <- res$log2FoldChange
    res$log2FoldChange <- shrunk[rownames(res), "log2FoldChange"]
    res$gene_id <- rownames(res)
    res <- merge(genes, res, by = "gene_id")
    res <- res[order(res$padj), ]

    res$change <- "not significant"
    res$change[res$padj < fdr_cutoff & res$log2FoldChange >  lfc_cutoff] <- paste("higher with", drug)
    res$change[res$padj < fdr_cutoff & res$log2FoldChange < -lfc_cutoff] <- paste("lower with", drug)
    cat(name, ":", sum(grepl("^higher", res$change)), "higher,",
        sum(grepl("^lower", res$change)), "lower\n")

    write.csv(res, paste0("results/tables/", name, "_all_genes.csv"), row.names = FALSE)
    write.csv(subset(res, change != "not significant"),
              paste0("results/tables/", name, "_significant.csv"), row.names = FALSE)
    results_list[[name]] <- res

    # Volcano plot: genes higher with the drug take the drug's colour.
    colors <- change_colors(paste("with", drug), treatment_colors[[drug]], treatment_colors[["DMSO"]])
    p <- ggplot(subset(res, !is.na(padj)), aes(log2FoldChange, -log10(padj), color = change)) +
      geom_point(size = 0.6) +
      geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = line_color) +
      geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", color = line_color) +
      scale_color_manual(values = colors) +
      labs(x = paste0("log2 fold change (", drug, " / DMSO)"), y = "-log10 FDR",
           title = paste0("O4+ OPCs, ", age, ": ", drug, " vs DMSO")) +
      theme_classic()
    ggsave(paste0("results/figures/", name, "_volcano.pdf"), p, width = 6, height = 5)
    ggsave(paste0("results/figures/", name, "_volcano.png"), p, width = 6, height = 5, dpi = 300)
  }
}


# 2. Hallmark GSEA for each inhibitor and age ------------------------------------

gsea_all <- do.call(rbind, lapply(names(results_list), function(name) {
  res <- results_list[[name]]
  res <- res[!is.na(res$stat), ]
  res <- res[order(-abs(res$stat)), ]
  res <- res[!duplicated(res$gene_name), ]
  set.seed(1)
  gsea <- as.data.frame(fgsea(hallmark, setNames(res$stat, res$gene_name),
                              minSize = 15, maxSize = 500))
  data.frame(comparison = name,
             gene_set = tolower(gsub("_", " ", sub("^HALLMARK_", "", gsea$pathway))),
             NES = round(gsea$NES, 2), padj = signif(gsea$padj, 2))
}))
write.csv(gsea_all, "results/tables/inhibitors_gsea_hallmark.csv", row.names = FALSE)

# One dot plot: gene sets significant in at least one comparison.
shown <- unique(gsea_all$gene_set[gsea_all$padj < 0.05])
plot_data <- subset(gsea_all, gene_set %in% shown)
plot_data$significant <- plot_data$padj < 0.05
p <- ggplot(plot_data, aes(comparison, gene_set, color = NES, size = -log10(padj))) +
  geom_point(aes(alpha = significant)) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.25), guide = "none") +
  scale_color_gradient2(low = treatment_colors[["DMSO"]], mid = "white",
                        high = treatment_colors[["KATi"]], midpoint = 0) +
  labs(x = NULL, y = NULL, title = "Hallmark gene sets: inhibitors vs DMSO",
       subtitle = "Faded: padj >= 0.05") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("results/figures/inhibitors_gsea_hallmark.pdf", p, width = 7, height = 1.5 + 0.18 * length(shown))
ggsave("results/figures/inhibitors_gsea_hallmark.png", p, width = 7, height = 1.5 + 0.18 * length(shown), dpi = 300)


# 3. Does KATi reverse the adult program? ---------------------------------------

age  <- read.csv("results/tables/o4_P60_vs_P5_all_genes.csv")
age  <- subset(age, change != "not significant")
kati <- results_list[["o4_P60_KATi_vs_DMSO"]]
both <- merge(age[, c("gene_id", "gene_name", "log2FoldChange", "change")],
              kati[, c("gene_id", "log2FoldChange", "padj")],
              by = "gene_id", suffixes = c("_age", "_KATi"))
rho <- cor(both$log2FoldChange_age, both$log2FoldChange_KATi, method = "spearman",
           use = "complete.obs")
cat("Age genes:", nrow(both), " Spearman rho (age change vs KATi change at P60):",
    round(rho, 2), "\n")
write.csv(both, "results/tables/o4_P60_KATi_vs_age_program.csv", row.names = FALSE)

p <- ggplot(both, aes(log2FoldChange_age, log2FoldChange_KATi, color = change)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_vline(xintercept = 0, color = "grey70") +
  geom_point(size = 0.8) +
  scale_color_manual(values = change_colors("P60", o4_p60_color, o4_p5_color), name = NULL) +
  labs(x = "log2 fold change with age (untreated P60 / P5)",
       y = "log2 fold change with KATi at P60 (KATi / DMSO)",
       title = "Does KATi reverse the adult program in O4+ OPCs?",
       subtitle = paste0("Genes that change with age (step 5); Spearman rho = ", round(rho, 2))) +
  theme_classic()
ggsave("results/figures/o4_P60_KATi_vs_age_program.pdf", p, width = 6.5, height = 5)
ggsave("results/figures/o4_P60_KATi_vs_age_program.png", p, width = 6.5, height = 5, dpi = 300)
