# Interactive volcano plots for the project page on the website.
#
# Writes one plotly chart file (JSON) per comparison. On the website, hovering
# over a point shows the gene name, its log2 fold change and its FDR.
# Same genes, cutoffs and colours as the volcano plots made by scripts 04 and 05.
#
# Run from the project folder, after scripts 04 and 05:
#   Rscript scripts/volcano_for_website.R
# Then copy results/figures/*_volcano.json to the website's
# _includes/h4k8ac-rnaseq/ folder.

library(jsonlite)
source("scripts/colors.R")   # figure colours, shared by all scripts

comparisons <- list(
  list(name = "o4_P60_vs_P5",     title = "O4+ OPCs, P60 vs P5",     fdr = 0.05, xlab = "log2 fold change (P60 / P5)",
       colors = change_colors("P60", o4_p60_color, o4_p5_color)),
  list(name = "pdgfra_P60_vs_P2", title = "PDGFRa+ OPCs, P60 vs P2", fdr = 0.01, xlab = "log2 fold change (P60 / P2)",
       colors = change_colors("P60", pdgfra_p60_color, pdgfra_p2_color))
)

for (comparison in comparisons) {

  res <- read.csv(paste0("results/tables/", comparison$name, "_all_genes.csv"))
  res <- subset(res, !is.na(padj))   # genes DESeq2 did not test have no FDR
  res$minus_log10_fdr <- -log10(res$padj)

  # One group of points (a "trace") per colour. Not significant goes first,
  # so the coloured points are drawn on top of the grey ones.
  traces <- list()
  for (group in c("not significant", "lower in P60", "higher in P60")) {
    genes <- res[res$change == group, ]
    traces[[group]] <- list(
      type = "scattergl",   # draws thousands of points quickly
      mode = "markers",
      name = paste0(group, " (", nrow(genes), ")"),
      x    = round(genes$log2FoldChange, 2),
      y    = round(genes$minus_log10_fdr, 2),
      text = genes$gene_name,
      marker = list(color = comparison$colors[[group]],
                    size  = ifelse(group == "not significant", 4, 6)),
      # What the hover box shows. <extra></extra> hides the trace name.
      hovertemplate = "<b>%{text}</b><br>log2FC: %{x}<br>-log10 FDR: %{y}<extra></extra>"
    )
  }

  # Dashed cutoff lines: |log2FC| = 1 and FDR = the cutoff for this comparison.
  cutoff_line <- list(color = "#888888", dash = "dash", width = 1)
  fdr_line <- -log10(comparison$fdr)
  shapes <- list(
    list(type = "line", xref = "x", yref = "paper", x0 = -1, x1 = -1, y0 = 0, y1 = 1, line = cutoff_line),
    list(type = "line", xref = "x", yref = "paper", x0 = 1, x1 = 1, y0 = 0, y1 = 1, line = cutoff_line),
    list(type = "line", xref = "paper", yref = "y", x0 = 0, x1 = 1, y0 = fdr_line, y1 = fdr_line, line = cutoff_line)
  )

  chart <- list(
    data = unname(traces),
    layout = list(
      title  = list(text = comparison$title),
      xaxis  = list(title = list(text = comparison$xlab), zeroline = FALSE),
      yaxis  = list(title = list(text = "-log10 FDR"), zeroline = FALSE),
      shapes = shapes,
      legend = list(orientation = "h", y = -0.2),
      height = 500
    )
  )

  out <- paste0("results/figures/", comparison$name, "_volcano.json")
  write_json(chart, out, auto_unbox = TRUE, digits = NA)
  cat(out, ":", nrow(res), "genes\n")
}
