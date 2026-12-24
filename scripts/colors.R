# Colours used in every figure, read by every R script with
# source("scripts/colors.R").
#
# Each sample group has one colour, everywhere: in PCA plots, score plots,
# volcano plots and GSEA bar charts. In a comparison, genes higher in a group
# take that group's colour. The palette is built from muted Nature Publishing
# Group (NPG) colours (ggsci package) and was checked to stay distinguishable
# for the three common types of colour blindness.

# Neonatal
pdgfra_p2_color  <- "#3A9481"   # PDGFRa+ OPCs, P2           muted persian green
o4_p5_color      <- "#C9604E"   # O4+ OPCs, P5               muted cinnabar (red)
ol_p18_color     <- "#B8963E"   # Plp1-GFP+ OLs, P18         muted mustard

# Adult
o4_p60_color     <- "#4A5D86"   # O4+ OPCs, P60              muted chambray (navy)
pdgfra_p60_color <- "#9C8DC9"   # PDGFRa+ cells, P60         soft lavender
preol_p60_color  <- "#5B4A2E"   # Plp1-GFP+ preOLs, P60      dark brown

# Inhibitor experiment (step 16)
treatment_colors <- c("DMSO"    = "#5A5A5A",   # dark grey; vehicle control
                      "KATi"    = "#A3466B",   # muted plum; KAT inhibitor
                      "SUV420i" = "#3F8A9E")   # muted teal; SUV420 inhibitor

ns_color   <- "#CFC4B6"   # light sandrift; not significant
line_color <- "#333333"   # cutoff lines

# Sample group labels as they appear in the figures.
sample_colors <- c("PDGFRa+ OPC P2" = pdgfra_p2_color,
                   "O4+ OPC P5"     = o4_p5_color,
                   "OL P18"         = ol_p18_color,
                   "O4+ OPC P60"    = o4_p60_color,
                   "PDGFRa+ OPC P60" = pdgfra_p60_color,
                   "OL P60"          = preol_p60_color)

# Colours for a volcano plot or GSEA bar chart. For example,
# change_colors("P60", o4_p60_color, o4_p5_color) gives
#   "higher in P60" = navy, "lower in P60" = red, "not significant" = grey.
change_colors <- function(label, higher_color, lower_color) {
  setNames(c(higher_color, lower_color, ns_color),
           c(paste("higher in", label), paste("lower in", label), "not significant"))
}
