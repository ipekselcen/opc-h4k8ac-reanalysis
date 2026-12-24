# Interactive GSEA bar charts for the project page on the website.
#
# Writes one plotly chart file (JSON) per comparison, for the Hallmark gene sets
# with padj < 0.05: the 10 strongest in each direction (furthest NES from zero),
# so the chart stays short. Hovering over a bar shows the NES, the adjusted
# p value and the leading-edge genes: the genes in the set that drive the
# result, strongest first. Same sets and colours as the bar charts made by script 07.
#
# Run from the project folder, after script 07:
#   Rscript scripts/gsea_for_website.R
# Then copy results/figures/*_gsea_hallmark.json to the website's
# _includes/h4k8ac-rnaseq/ folder.

library(jsonlite)
source("scripts/colors.R")   # figure colours, shared by all scripts

comparisons <- list(
  list(name = "o4_P60_vs_P5",     title = "Hallmark gene sets, O4+ OPCs, P60 vs P5",
       colors = change_colors("P60", o4_p60_color, o4_p5_color)),
  list(name = "pdgfra_P60_vs_P2", title = "Hallmark gene sets, PDGFRa+ OPCs, P60 vs P2",
       colors = change_colors("P60", pdgfra_p60_color, pdgfra_p2_color))
)

top_n <- 10          # gene sets shown in each direction
max_genes <- 60      # longest gene list shown in the hover box
genes_per_line <- 10

for (comparison in comparisons) {

  gsea <- read.csv(paste0("results/tables/", comparison$name, "_gsea_hallmark_significant.csv"))
  n_significant <- nrow(gsea)

  # Keep the 10 highest NES (higher in P60) and the 10 lowest (lower in P60).
  up   <- gsea[gsea$NES > 0, ]
  down <- gsea[gsea$NES < 0, ]
  up   <- head(up[order(up$NES, decreasing = TRUE), ], top_n)
  down <- head(down[order(down$NES), ], top_n)
  gsea <- rbind(up, down)

  # Build the hover text for each gene set: up to 60 leading-edge genes,
  # 10 per line, so the box stays readable.
  gsea$hover_genes <- ""
  for (i in seq_len(nrow(gsea))) {
    genes <- strsplit(gsea$leadingEdge[i], ";")[[1]]
    shown <- head(genes, max_genes)
    lines <- split(shown, ceiling(seq_along(shown) / genes_per_line))
    text  <- paste(sapply(lines, paste, collapse = ", "), collapse = "<br>")
    if (length(genes) > max_genes) {
      text <- paste0(text, "<br>... and ", length(genes) - max_genes, " more")
    }
    gsea$hover_genes[i] <- paste0("Leading-edge genes (", length(genes), " of ",
                                  gsea$size[i], " in the set):<br>", text)
  }

  # One group of bars (a "trace") per direction, so each gets its colour and
  # its own legend entry.
  traces <- list()
  for (group in c("lower in P60", "higher in P60")) {
    sets <- gsea[gsea$direction == group, ]
    traces[[group]] <- list(
      type = "bar",
      orientation = "h",
      name = group,
      # I() keeps these as lists in the JSON even when there is only one set.
      x    = I(round(sets$NES, 2)),
      y    = I(sets$name),
      customdata = cbind(signif(sets$padj, 2), sets$hover_genes),
      marker = list(color = comparison$colors[[group]]),
      # What the hover box shows. <extra></extra> hides the trace name.
      hovertemplate = paste0("<b>%{y}</b><br>NES: %{x}<br>padj: %{customdata[0]}<br>",
                             "%{customdata[1]}<extra></extra>")
    )
  }

  # Order the bars by NES, highest at the top (plotly draws the first
  # category at the bottom).
  set_order <- gsea$name[order(gsea$NES)]

  chart <- list(
    data = unname(traces),
    layout = list(
      title  = list(text = comparison$title),
      xaxis  = list(title = list(text = "normalized enrichment score (NES)"),
                    zeroline = TRUE),
      yaxis  = list(categoryorder = "array", categoryarray = set_order,
                    automargin = TRUE),
      barmode = "relative",
      bargap  = 0.2,
      legend  = list(orientation = "h", y = -0.12),
      height  = 160 + 22 * nrow(gsea),
      hoverlabel = list(align = "left")
    )
  )

  out <- paste0("results/figures/", comparison$name, "_gsea_hallmark.json")
  write_json(chart, out, auto_unbox = TRUE, digits = NA)
  cat(out, ":", nrow(gsea), "of", n_significant, "significant gene sets shown\n")
}
