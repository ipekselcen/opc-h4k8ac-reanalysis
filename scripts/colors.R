# Colours used in every figure: earth tones, checked to stay distinguishable
# for the three common types of colour blindness.
# One colour per age: neonatal is clay, adult is slate blue, everywhere.
# Read by every R script with source("scripts/colors.R").

neonatal_color <- "#C26A45"   # clay; P2 and P5
adult_color    <- "#3A5F7D"   # slate blue; P60
ns_color       <- "#C4BCAE"   # stone gray; not significant
line_color     <- "#333333"   # cutoff lines

age_colors <- c("P2" = neonatal_color, "P5" = neonatal_color, "P60" = adult_color)

change_colors <- c("higher in P60"   = adult_color,
                   "lower in P60"    = neonatal_color,
                   "not significant" = ns_color)

# Cell type (OPC vs pre-myelinating OL) uses two other colours,
# so it is never confused with age.
opc_color   <- "#A87D1A"   # ochre
preol_color <- "#7A4E6E"   # plum

cell_colors <- c("PDGFRa" = opc_color, "preOL" = preol_color)

cell_change_colors <- c("higher in preOL" = preol_color,
                        "lower in preOL"  = opc_color,
                        "not significant" = ns_color)
