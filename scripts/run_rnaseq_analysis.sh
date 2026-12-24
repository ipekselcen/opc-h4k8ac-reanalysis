#!/usr/bin/env bash
# Run every R step of the RNA-seq analysis, in order, after steps 1-3
# (reference, download, trimming and quantification) have finished.
#
# Run from the project folder:  bash scripts/run_rnaseq_analysis.sh
# Each step writes its own log to logs/<step>.log; the script stops at the
# first step that fails.

set -euo pipefail
mkdir -p logs

steps=(
  04_deseq2_pdgfra_p2_vs_p60   # PDGFRa+ P60 vs P2
  05_deseq2_o4_p5_vs_p60       # O4+ P60 vs P5
  06_deseq2_opc_vs_ol          # OPC vs oligodendrocyte, neonatal and adult
  07_gsea_age                  # GSEA for both age comparisons
  08_gsea_enrichment_plots     # E2F enrichment plots
  09_lineage_overview          # marker heatmap, OPC-to-OL score
  13_lipid_programs            # lipid pathway GSEA and scores
  15_qc_summary                # mapping rates, read counts, sex genes
  volcano_for_website          # interactive volcano plots (JSON)
  gsea_for_website             # interactive GSEA bar charts (JSON)
  16_deseq2_inhibitors         # KAT and SUV420 inhibitors vs DMSO (needs the inhibitor samples)
)

for step in "${steps[@]}"; do
  echo "Running $step"
  Rscript "scripts/$step.R" > "logs/$step.log" 2>&1
done
echo "All steps finished."
