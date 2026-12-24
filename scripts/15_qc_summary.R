# Step 15. Quality control summary for every quantified RNA-seq sample.
#
# For each sample:
#   reads_millions   read pairs in GEO (from the sample sheet)
#   salmon_millions  read pairs salmon processed, after trimming (step 3)
#   mapped_percent   share of those that salmon assigned to transcripts
#   library_type     strandedness salmon detected (ISR = stranded, reverse)
#   Xist, chrY       sex check: Xist TPM (female) and the summed TPM of four
#                    Y-chromosome genes (male: Ddx3y, Eif2s3y, Kdm5d, Uty)
#   sex              female if Xist is high and chrY low, male if the reverse,
#                    mixed if both (cells pooled from several animals)
#
# Run from the project folder, after step 3:
#   Rscript scripts/15_qc_summary.R

library(jsonlite)
library(tximport)

samples <- read.delim("config/samples_rnaseq.tsv")
samples <- samples[file.exists(file.path("data/salmon", samples$sample, "quant.sf")), ]

# Salmon's own summary of each run.
meta <- lapply(samples$sample, function(s) {
  read_json(file.path("data/salmon", s, "aux_info/meta_info.json"))
})
samples$salmon_millions <- round(sapply(meta, function(m) m$num_processed) / 1e6, 1)
samples$mapped_percent  <- round(sapply(meta, function(m) m$percent_mapped), 1)
samples$library_type    <- sapply(meta, function(m) paste(unlist(m$library_types), collapse = ","))

# Sex genes, in TPM.
tx2gene <- read.delim("data/reference/tx2gene.tsv")
genes   <- unique(tx2gene[, c("gene_id", "gene_name")])
files   <- setNames(file.path("data/salmon", samples$sample, "quant.sf"), samples$sample)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                dropInfReps = TRUE)
tpm <- txi$abundance
rownames(tpm) <- genes$gene_name[match(rownames(tpm), genes$gene_id)]

y_genes <- c("Ddx3y", "Eif2s3y", "Kdm5d", "Uty")
samples$Xist <- round(tpm["Xist", samples$sample], 1)
samples$chrY <- round(colSums(tpm[y_genes, samples$sample]), 1)
samples$sex  <- ifelse(samples$Xist >= 5 & samples$chrY < 5, "female",
                ifelse(samples$Xist < 5 & samples$chrY >= 5, "male",
                ifelse(samples$Xist >= 5 & samples$chrY >= 5, "mixed", "unclear")))

qc <- samples[, c("sample", "dataset", "read_length", "million_reads", "salmon_millions",
                  "mapped_percent", "library_type", "Xist", "chrY", "sex")]
names(qc)[names(qc) == "million_reads"] <- "reads_millions"
print(qc, row.names = FALSE)
write.csv(qc, "results/tables/qc_summary.csv", row.names = FALSE)
