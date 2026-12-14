# Colours used in every figure: muted versions of the Nature Publishing Group
# (NPG) palette from the ggsci package, checked to stay distinguishable for the
# three common types of colour blindness.
# One colour per age: neonatal is red, adult is navy, everywhere.
# Read by every R script with source("scripts/colors.R").

neonatal_color <- "#C9604E"   # muted cinnabar; P2 and P5
adult_color    <- "#4A5D86"   # muted chambray (navy); P60
ns_color       <- "#CFC4B6"   # light sandrift; not significant
line_color     <- "#333333"   # cutoff lines

age_colors <- c("P2" = neonatal_color, "P5" = neonatal_color, "P60" = adult_color)

change_colors <- c("higher in P60"   = adult_color,
                   "lower in P60"    = neonatal_color,
                   "not significant" = ns_color)

# Cell type (OPC vs pre-myelinating OL) uses two other colours,
# so it is never confused with age.
opc_color   <- "#3A9481"   # muted persian green
preol_color <- "#B8963E"   # muted mustard

cell_colors <- c("PDGFRa" = opc_color, "preOL" = preol_color)

cell_change_colors <- c("higher in preOL" = preol_color,
                        "lower in preOL"  = opc_color,
                        "not significant" = ns_color)
