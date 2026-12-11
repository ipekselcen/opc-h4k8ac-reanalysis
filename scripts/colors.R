# Colours used in every figure, from the Okabe-Ito palette (colour-blind safe).
# One colour per age: neonatal is vermillion, adult is blue, everywhere.
# Read by every R script with source("scripts/colors.R").

neonatal_color <- "#D55E00"   # P2 and P5
adult_color    <- "#0072B2"   # P60
ns_color       <- "#BBBBBB"   # not significant
line_color     <- "#333333"   # cutoff lines

age_colors <- c("P2" = neonatal_color, "P5" = neonatal_color, "P60" = adult_color)

change_colors <- c("higher in P60"   = adult_color,
                   "lower in P60"    = neonatal_color,
                   "not significant" = ns_color)

# Cell type (OPC vs pre-myelinating OL) uses two other Okabe-Ito colours,
# so it is never confused with age.
opc_color   <- "#009E73"   # bluish green
preol_color <- "#CC79A7"   # reddish purple

cell_colors <- c("PDGFRa" = opc_color, "preOL" = preol_color)

cell_change_colors <- c("higher in preOL" = preol_color,
                        "lower in preOL"  = opc_color,
                        "not significant" = ns_color)
