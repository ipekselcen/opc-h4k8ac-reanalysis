# Step 13. Lipid programs: OPCs vs oligodendrocytes, and O4+ vs PDGFRa+ OPCs.
#
# Samples  PDGFRa+ OPCs, P2         sorted from brain   GSE66047
#          Plp1-GFP+ OLs, P18       sorted from brain   GSE66047
#          O4+ OPCs, P5 and P60     sorted, cultured    GSE263808 (untreated)
#          P60 PDGFRa+ and P60 OLs  sorted from brain   GSE122446, shown but flagged:
#                                   the P60 "OPCs" look like OLs (script 09)
#
# Two questions:
#   1. Which lipid pathways change as OPCs become OLs? Clean comparison:
#      P2 OPCs vs P18 OLs, one study (script 06). Here: GSEA on lipid gene sets.
#   2. How do O4+ and PDGFRa+ OPCs differ in lipid programs? These come from
#      different studies and preparations, so a direct test would mostly
#      measure batch. Instead each pathway gets a score within each sample:
#      the average rank of its genes in that sample's own expression list,
#      from 0 (lowest-expressed gene) to 1 (highest). A batch shift that moves
#      all genes together does not change ranks.
#
# Run from the project folder, after scripts 05 and 06:
#   Rscript scripts/13_lipid_programs.R

library(tximport)
library(fgsea)
library(msigdbr)
library(ggplot2)
source("scripts/colors.R")   # figure colours, shared by all scripts


# 1. Lipid pathways ------------------------------------------------------------
# Short, hand-picked lists of well-known enzymes and transporters, so each
# score is easy to interpret. Two MSigDB Hallmark sets are added as a check.

pathways <- list(
  "cholesterol synthesis" = c("Hmgcs1", "Hmgcr", "Mvk", "Pmvk", "Mvd", "Idi1", "Fdps",
                              "Fdft1", "Sqle", "Lss", "Cyp51", "Msmo1", "Nsdhl",
                              "Hsd17b7", "Sc5d", "Dhcr7", "Dhcr24"),
  "cholesterol uptake"    = c("Ldlr", "Lrp1", "Npc1", "Npc2", "Scarb1"),
  "cholesterol export"    = c("Abca1", "Abcg1", "Apoe", "Nr1h2", "Nr1h3"),
  "fatty acid synthesis"  = c("Acly", "Acaca", "Fasn", "Scd1", "Scd2", "Elovl1",
                              "Elovl5", "Elovl6", "Elovl7", "Fads1", "Fads2"),
  "fatty acid oxidation"  = c("Cpt1a", "Cpt2", "Acadm", "Acadl", "Acadvl", "Hadha",
                              "Hadhb", "Acaa2", "Acox1", "Ehhadh", "Ppara"),
  "myelin lipids"         = c("Ugt8a", "Gal3st1", "Fa2h", "Cers2", "Sptlc2", "Aspa",
                              "Far1", "Gnpat", "Agps")   # galactolipids, sphingolipids, plasmalogens
)

hallmark <- msigdbr(db_species = "MM", species = "Mus musculus", collection = "MH")
pathways[["Hallmark cholesterol homeostasis"]] <-
  unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_CHOLESTEROL_HOMEOSTASIS"])
pathways[["Hallmark fatty acid metabolism"]] <-
  unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_FATTY_ACID_METABOLISM"])


# 2. Question 1: OPC vs OL (P2 vs P18), GSEA on the lipid pathways ----------------

res <- read.csv("results/tables/neonatal_OL_vs_OPC_all_genes.csv")
res <- res[!is.na(res$stat), ]
res <- res[order(-abs(res$stat)), ]
res <- res[!duplicated(res$gene_name), ]
ranks <- setNames(res$stat, res$gene_name)

set.seed(1)
gsea_ol <- fgsea(pathways, ranks, minSize = 5, maxSize = 500)

# The same pathways in the O4+ age comparison (script 05), for side-by-side reading.
res <- read.csv("results/tables/o4_P60_vs_P5_all_genes.csv")
res <- res[!is.na(res$stat), ]
res <- res[order(-abs(res$stat)), ]
res <- res[!duplicated(res$gene_name), ]
set.seed(1)
gsea_o4 <- fgsea(pathways, setNames(res$stat, res$gene_name), minSize = 5, maxSize = 500)

gsea_table <- data.frame(
  pathway = gsea_ol$pathway,
  genes   = gsea_ol$size,
  NES_OL_vs_OPC   = round(gsea_ol$NES, 2),
  padj_OL_vs_OPC  = signif(gsea_ol$padj, 2),
  NES_O4_P60_vs_P5  = round(gsea_o4$NES[match(gsea_ol$pathway, gsea_o4$pathway)], 2),
  padj_O4_P60_vs_P5 = signif(gsea_o4$padj[match(gsea_ol$pathway, gsea_o4$pathway)], 2)
)
gsea_table <- gsea_table[match(names(pathways), gsea_table$pathway), ]
print(gsea_table, row.names = FALSE)
write.csv(gsea_table, "results/tables/lipid_pathways_gsea.csv", row.names = FALSE)


# 3. Question 2: pathway scores within each sample --------------------------------

samples <- read.delim("config/samples_rnaseq.tsv")
samples <- subset(samples, genotype == "WT" & treatment == "untreated" &
                    cell_type %in% c("PDGFRa", "OL", "O4", "preOL"))
samples$group <- with(samples, ifelse(cell_type == "O4", paste("O4+ OPC", age),
                                ifelse(cell_type == "PDGFRa", paste("PDGFRa+ OPC", age),
                                       paste("OL", age))))
group_order <- c("PDGFRa+ OPC P2", "O4+ OPC P5", "O4+ OPC P60", "OL P18",
                 "PDGFRa+ OPC P60", "OL P60")
samples$group <- factor(samples$group, levels = group_order)
samples$flag  <- ifelse(samples$dataset == "GSE122446", "P60 pair (OL-like 'OPCs')", "clean")
samples <- samples[order(samples$group), ]
print(table(samples$group))

tx2gene <- read.delim("data/reference/tx2gene.tsv")
genes   <- unique(tx2gene[, c("gene_id", "gene_name")])
files   <- file.path("data/salmon", samples$sample, "quant.sf")
names(files) <- samples$sample
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                dropInfReps = TRUE)
tpm <- txi$abundance
rownames(tpm) <- genes$gene_name[match(rownames(tpm), genes$gene_id)]
tpm <- tpm[!duplicated(rownames(tpm)), ]

# Rank genes within each sample, using genes expressed somewhere (TPM >= 1 in
# at least 3 samples). 0 = lowest, 1 = highest in that sample.
tpm <- tpm[rowSums(tpm >= 1) >= 3, ]
pct_rank <- apply(tpm, 2, function(x) (rank(x) - 1) / (length(x) - 1))

scores <- do.call(rbind, lapply(names(pathways), function(p) {
  g <- intersect(pathways[[p]], rownames(pct_rank))
  data.frame(pathway = p, sample = colnames(pct_rank),
             score = colMeans(pct_rank[g, , drop = FALSE]), genes_used = length(g))
}))
scores <- merge(scores, samples[, c("sample", "group", "flag")], by = "sample")
scores$pathway <- factor(scores$pathway, levels = names(pathways))

group_means <- aggregate(score ~ pathway + group, data = scores, FUN = mean)
wide <- reshape(group_means, idvar = "pathway", timevar = "group", direction = "wide")
names(wide) <- sub("^score\\.", "", names(wide))
wide[, -1] <- round(wide[, -1], 2)
print(wide, row.names = FALSE)
write.csv(wide, "results/tables/lipid_pathway_scores.csv", row.names = FALSE)

group_colors <- c("PDGFRa+ OPC P2" = opc_color, "O4+ OPC P5" = neonatal_color,
                  "O4+ OPC P60" = adult_color, "OL P18" = ol_color,
                  "PDGFRa+ OPC P60" = "grey60", "OL P60" = "grey40")
p <- ggplot(scores, aes(group, score, color = group, shape = flag)) +
  geom_point(size = 2.5, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  facet_wrap(~ pathway, ncol = 4) +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_shape_manual(values = c("clean" = 16, "P60 pair (OL-like 'OPCs')" = 1), name = NULL) +
  labs(x = NULL, y = "pathway score (average gene rank within the sample, 0-1)",
       title = "Lipid programs across OPCs and oligodendrocytes") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank(),
        legend.position = "bottom")
ggsave("results/figures/lipid_pathway_scores.pdf", p, width = 10, height = 6.5)
ggsave("results/figures/lipid_pathway_scores.png", p, width = 10, height = 6.5, dpi = 300)

# Main figure (also used on the website): the four clean groups and the six
# hand-picked pathways only.
main <- subset(scores, flag == "clean" & !grepl("^Hallmark", pathway))
main$group <- droplevels(main$group)
p <- ggplot(main, aes(group, score, color = group)) +
  geom_point(size = 2.5, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  facet_wrap(~ pathway, ncol = 3) +
  scale_color_manual(values = group_colors, guide = "none") +
  labs(x = NULL, y = "pathway score (average gene rank within the sample, 0-1)",
       title = "Lipid programs in OPCs and oligodendrocytes") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())
ggsave("results/figures/lipid_pathway_scores_main.pdf", p, width = 8, height = 5.5)
ggsave("results/figures/lipid_pathway_scores_main.png", p, width = 8, height = 5.5, dpi = 300)
