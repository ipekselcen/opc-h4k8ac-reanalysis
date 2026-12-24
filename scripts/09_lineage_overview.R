# Step 9. All four groups together: where do adult OPCs sit between OPC and OL?
#
# Samples  neonatal  P2 PDGFRa+ OPCs and P18 Plp1-GFP+ OLs   (GSE66047)
#          adult     P60 PDGFRa+ OPCs and P60 Plp1-GFP+ OLs  (GSE122446)
#
# The two ages come from different studies (library kit, read length), so
# comparing raw expression across ages mixes age with batch. Each part below
# is built to limit that:
#
#   1. Marker heatmap   expression of known marker genes in every sample.
#                       Large marker differences (tens- to hundreds-fold) are
#                       far bigger than any batch effect.
#   2. OPC-to-OL score  the OPC and OL genes are defined within one study (the
#                       neonatal comparison from script 06). Each sample then
#                       gets a score from its own OL genes minus its own OPC
#                       genes, so a batch shift that moves all genes together
#                       cancels out. Scaled so that P2 OPCs = 0 and P18 OLs = 1.
#   3. Shared program   fold changes of the neonatal and adult OL-vs-OPC
#                       comparisons (script 06), each made within one study.
#                       Genes that change the same way in both are the core
#                       differentiation program.
#
# Run from the project folder, after script 06:
#   Rscript scripts/09_lineage_overview.R

library(tximport)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts


# 0. Expression (TPM) of every gene in all 12 samples --------------------------

samples <- read.delim("config/samples_rnaseq.tsv")
samples <- subset(samples, genotype == "WT" &
                    ((dataset == "GSE66047"  & cell_type %in% c("PDGFRa", "OL")) |
                     (dataset == "GSE122446" & cell_type %in% c("PDGFRa", "preOL"))))
samples$cell  <- ifelse(samples$cell_type == "PDGFRa", "OPC", "OL")
samples$group <- factor(paste(samples$age, samples$cell),
                        levels = c("P2 OPC", "P18 OL", "P60 OPC", "P60 OL"))
samples <- samples[order(samples$group), ]
print(samples[, c("sample", "dataset", "group")])

tx2gene <- read.delim("data/reference/tx2gene.tsv")
genes   <- unique(tx2gene[, c("gene_id", "gene_name")])
files   <- file.path("data/salmon", samples$sample, "quant.sf")
names(files) <- samples$sample
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                dropInfReps = TRUE)

# log2(TPM + 1): TPM already corrects for library size and gene length.
log_tpm <- log2(txi$abundance + 1)
rownames(log_tpm) <- genes$gene_name[match(rownames(log_tpm), genes$gene_id)]


# 1. Marker heatmap ------------------------------------------------------------

markers <- data.frame(
  gene  = c("Pdgfra", "Cspg4", "Ptprz1", "Sox6",       # OPC
            "Mki67", "Top2a",                         # dividing cells
            "Bcas1", "Enpp6", "Tcf7l2",               # newly formed OL
            "Plp1", "Mbp", "Mog", "Mobp", "Opalin",   # myelinating OL
            "Gfap", "Snap25", "Cx3cr1"),              # astrocyte, neuron, microglia
  stage = rep(c("OPC", "dividing", "newly formed OL", "myelinating OL", "other cells"),
              times = c(4, 2, 3, 5, 3))
)
markers$stage <- factor(markers$stage, levels = unique(markers$stage))

heat <- data.frame(
  gene   = rep(markers$gene, times = nrow(samples)),
  stage  = rep(markers$stage, times = nrow(samples)),
  sample = rep(samples$sample, each = nrow(markers)),
  group  = rep(samples$group, each = nrow(markers)),
  value  = as.vector(log_tpm[markers$gene, samples$sample])
)
heat$gene   <- factor(heat$gene, levels = rev(markers$gene))
heat$sample <- factor(heat$sample, levels = samples$sample)

p <- ggplot(heat, aes(sample, gene, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#F7F4EF", high = line_color, name = "log2(TPM + 1)") +
  facet_grid(stage ~ group, scales = "free", space = "free") +
  labs(x = NULL, y = NULL, title = "Marker genes across the oligodendrocyte lineage") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_blank(), panel.grid = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0))
ggsave("results/figures/lineage_markers_heatmap.pdf", p, width = 8, height = 5.5)
ggsave("results/figures/lineage_markers_heatmap.png", p, width = 8, height = 5.5, dpi = 300)

marker_means <- sapply(levels(samples$group), function(g)
  round(rowMeans(txi$abundance[genes$gene_id[match(markers$gene, genes$gene_name)],
                               samples$sample[samples$group == g], drop = FALSE]), 1))
marker_means <- data.frame(gene = markers$gene, stage = markers$stage, marker_means,
                           check.names = FALSE)
print(marker_means, row.names = FALSE)
write.csv(marker_means, "results/tables/lineage_markers_mean_tpm.csv", row.names = FALSE)


# 2. OPC-to-OL score -----------------------------------------------------------

# The 100 most significant genes in each direction in the neonatal comparison,
# with at least a 4-fold change.
neo <- read.csv("results/tables/neonatal_OL_vs_OPC_all_genes.csv")
neo <- subset(neo, !is.na(padj) & padj < 0.05 & gene_name %in% rownames(log_tpm))
ol_genes  <- head(neo$gene_name[neo$log2FoldChange >  2], 100)
opc_genes <- head(neo$gene_name[neo$log2FoldChange < -2], 100)

# Each sample: average OL-gene expression minus average OPC-gene expression.
raw_score <- colMeans(log_tpm[ol_genes, samples$sample]) -
             colMeans(log_tpm[opc_genes, samples$sample])

# Rescale: 0 = average P2 OPC, 1 = average P18 OL.
start <- mean(raw_score[samples$group == "P2 OPC"])
end   <- mean(raw_score[samples$group == "P18 OL"])
samples$score <- (raw_score[samples$sample] - start) / (end - start)

score_table <- samples[, c("sample", "dataset", "group", "score")]
score_table$score <- round(score_table$score, 2)
print(score_table, row.names = FALSE)
write.csv(score_table, "results/tables/lineage_opc_to_ol_score.csv", row.names = FALSE)

p <- ggplot(samples, aes(group, score, color = group)) +
  geom_hline(yintercept = c(0, 1), linetype = "dashed", color = "grey70") +
  geom_point(size = 3, position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  scale_color_manual(values = c("P2 OPC" = pdgfra_p2_color, "P18 OL" = ol_p18_color,
                                "P60 OPC" = pdgfra_p60_color, "P60 OL" = preol_p60_color),
                     guide = "none") +
  scale_y_continuous(breaks = seq(-0.5, 1.5, 0.25)) +
  labs(x = NULL, y = "OPC-to-OL score (0 = P2 OPC, 1 = P18 OL)", color = NULL,
       title = "Where do adult OPCs sit between OPC and OL?",
       subtitle = "Score from 100 OPC and 100 OL genes defined in the neonatal comparison") +
  theme_classic(base_size = 11)
ggsave("results/figures/lineage_opc_to_ol_score.pdf", p, width = 6, height = 4.5)
ggsave("results/figures/lineage_opc_to_ol_score.png", p, width = 6, height = 4.5, dpi = 300)


# 3. Shared differentiation program --------------------------------------------

adult <- read.csv("results/tables/adult_OL_vs_OPC_all_genes.csv")
both  <- merge(read.csv("results/tables/neonatal_OL_vs_OPC_all_genes.csv")[, c("gene_name", "log2FoldChange", "change")],
               adult[, c("gene_name", "log2FoldChange", "change")],
               by = "gene_name", suffixes = c("_neonatal", "_adult"))
both <- both[!duplicated(both$gene_name), ]

both$group <- "other genes"
both$group[both$change_neonatal == "higher in OLs" & both$change_adult == "higher in OLs"] <- "higher in OLs at both ages"
both$group[both$change_neonatal == "lower in OLs"  & both$change_adult == "lower in OLs"]  <- "lower in OLs at both ages"
print(table(both$group))
rho <- cor(both$log2FoldChange_neonatal, both$log2FoldChange_adult,
           method = "spearman", use = "complete.obs")
cat("Spearman correlation of fold changes:", round(rho, 2), "\n")
write.csv(subset(both, group != "other genes"),
          "results/tables/lineage_shared_ol_program.csv", row.names = FALSE)

program_colors <- c("higher in OLs at both ages" = ol_p18_color,
                    "lower in OLs at both ages"  = pdgfra_p2_color,
                    "other genes"                = ns_color)
p <- ggplot(both[order(both$group != "other genes"), ],
            aes(log2FoldChange_neonatal, log2FoldChange_adult, color = group)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_vline(xintercept = 0, color = "grey70") +
  geom_point(size = 0.6) +
  scale_color_manual(values = program_colors) +
  labs(x = "log2 fold change, neonatal (P18 OL / P2 OPC)",
       y = "log2 fold change, adult (P60 OL / P60 OPC)", color = NULL,
       title = "OL vs OPC: neonatal and adult",
       subtitle = paste0("Spearman rho = ", round(rho, 2))) +
  theme_classic(base_size = 11)
ggsave("results/figures/lineage_shared_program.pdf", p, width = 7, height = 5)
ggsave("results/figures/lineage_shared_program.png", p, width = 7, height = 5, dpi = 300)
