# network_figure.R
# Network visualization: OTC drugs and their Major (clinically dangerous) interactions.
# The full network (1,959 drugs, ~235,000 edges) is too dense to draw, so this shows
# only the Major interactions that involve at least one OTC drug.
#
#   Blue nodes   OTC drugs, sized by their number of Major interactions
#   Grey nodes   prescription drugs, sized by how many OTC drugs they have a
#                Major interaction with (big grey = a risk shared by many OTC drugs)
#   Orange lines Major interactions
#
# Output: output/otc_major_network.png (cream background to match the slides)

source("scripts/analysis_setup.R")

otc_names <- V(g)$name[V(g)$group == "OTC"]
el <- as_edgelist(g)
keep <- E(g)$severity == "Major" & (el[, 1] %in% otc_names | el[, 2] %in% otc_names)
h <- subgraph.edges(g, E(g)[keep], delete.vertices = TRUE)

is_otc <- V(h)$name %in% otc_names
k      <- degree(h)        # OTC drug: its Major interactions; other drug: its OTC partners

V(h)$color        <- ifelse(is_otc, "#2b7bd6", "grey70")
V(h)$frame.color  <- NA
V(h)$size         <- ifelse(is_otc, 2 + 0.75 * sqrt(k), 0.8 + 0.5 * sqrt(k))
E(h)$color        <- adjustcolor("#e8590c", alpha.f = 0.35)
E(h)$width        <- 0.5

# Labels: the 10 OTC drugs with the most Major interactions (about two thirds of all
# OTC Major interactions). Bracketed parts of names are dropped, e.g.
# "Polyethylene glycol (3350 with electrolytes)".
top_otc <- names(sort(k[is_otc], decreasing = TRUE))[1:10]
V(h)$label       <- ifelse(V(h)$name %in% top_otc, sub(" \\(.*\\)$", "", V(h)$name), NA)
# Ibuprofen and naproxen share almost the same partners, so their nodes overlap:
# one combined label instead of two colliding ones.
V(h)$label[V(h)$name == "Ibuprofen"] <- "Ibuprofen & naproxen"
V(h)$label[V(h)$name == "Naproxen"]  <- NA
V(h)$label.color <- "#12355e"
V(h)$label.font  <- 2

set.seed(42)
lay <- layout_with_kk(h)

png(file.path(OUT, "otc_major_network.png"), width = 2400, height = 1800, res = 200,
    bg = "#f5f2eb")
par(mar = c(0, 0, 2, 0))
# Draw OTC drugs last so they sit on top of the grey nodes.
ord <- order(is_otc)
h <- permute(h, match(seq_len(vcount(h)), ord)); lay <- lay[ord, ]
plot(h, layout = lay, vertex.label.cex = 0.8, vertex.label.family = "sans",
     vertex.label.dist = 1.2, vertex.label.degree = -pi / 2)
title(sprintf("Major interactions of OTC drugs (%d OTC drugs, %d other drugs, %d interactions)",
              sum(is_otc), sum(!is_otc), ecount(h)), cex.main = 1)
legend("bottomleft", bty = "n", cex = 0.85,
       legend = c("OTC drug (size = Major interactions)",
                  "Other drug (size = number of OTC partners)", "Major interaction"),
       pch = c(16, 16, NA), lty = c(NA, NA, 1), lwd = c(NA, NA, 2),
       col = c("#2b7bd6", "grey70", "#e8590c"), pt.cex = c(2, 1.4, NA))
invisible(dev.off())
message("wrote ", file.path(OUT, "otc_major_network.png"))

cat("\nPrescription drugs with a Major interaction with the most OTC drugs:\n")
print(sort(k[!is_otc], decreasing = TRUE)[1:5])


# ---- Title-slide version ------------------------------------------------------------
# Same network and layout, transparent background, no labels/title/legend
# colours so it glows on the dark title slide (navy #15232e). 
bg_plot <- function(file, bg) {
  png(file, width = 2400, height = 1800, res = 200, bg = bg)
  par(mar = c(0, 0, 0, 0))
  plot(h, layout = lay, vertex.label = NA,
       vertex.color = ifelse(V(h)$group == "OTC", "#5aa9ff", adjustcolor("#a9bccf", 0.8)),
       edge.color = adjustcolor("#ff8a3d", alpha.f = 0.35))
  invisible(dev.off())
}
bg_plot(file.path(OUT, "otc_major_network_title.png"), "transparent")
message("wrote ", file.path(OUT, "otc_major_network_title.png"))
