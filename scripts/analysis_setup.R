# analysis_setup.R
# Shared setup for every analysis script (RQ1-RQ4, network_summary.R).
# Each analysis script starts with:  source("scripts/analysis_setup.R")
# Run all scripts from the project root, e.g.  Rscript scripts/RQ3_Centrality.R
#
# Provides:
#   g        the full interaction network (data/final/network.rds)
#   g_major  only Major-severity interactions, largest connected piece
#   nodes    one row per drug in g, with degree/strength computed on g
#   pct_below(x)  share of all drugs with a lower value (percentile, 0-100)
#   OUT      output folder for tables and figures ("output/")
# Needs only base R + igraph.

suppressPackageStartupMessages(library(igraph))

if (!file.exists("data/final/network.rds")) {
  stop("Run this from the project root (the folder that contains data/ and scripts/).")
}

OUT <- "output"
dir.create(OUT, showWarnings = FALSE)

# Fixed seed: eigenvector centrality starts from a random vector, and Louvain (RQ4)
# is random, so results are only reproducible with a seed.
set.seed(421)

g <- readRDS("data/final/network.rds")

# Major-only network: the clinically dangerous interactions. The full network is
# dense (~12% of all pairs), so centrality and communities there mostly repeat
# degree; the Major-only network is the comparison that shows what severity changes.
g_major <- subgraph.edges(g, E(g)[severity == "Major"], delete.vertices = TRUE)
comp <- components(g_major)
g_major <- induced_subgraph(g_major, comp$membership == which.max(comp$csize))

# "Canadian" = has an ATC group, i.e. sold in Canada. Prescription drugs without one
# are only in DDInter (international) and have lower degrees, so RQ1 compares OTC
# drugs with Canadian prescription drugs as well as with all prescription drugs.
has_atc <- function(x) !is.na(x) & x != "" & x != "NA"

# Degree recomputed on g so every measure comes from the same object. The values
# match drugs.csv: the 12 drugs outside the largest connected piece form small
# separate clusters (mostly ophthalmic glaucoma drugs such as latanoprost), and
# their 22 edges only connect those drugs to each other.
nodes <- data.frame(
  name            = V(g)$name,
  group           = V(g)$group,
  atc_group       = ifelse(has_atc(V(g)$atc_group), V(g)$atc_group, NA),
  degree          = degree(g),
  weighted_degree = strength(g, weights = E(g)$weight),
  stringsAsFactors = FALSE,
  row.names = NULL
)
nodes$rx_group <- ifelse(nodes$group != "Prescription", nodes$group,
                  ifelse(is.na(nodes$atc_group), "Prescription (not in Canada)",
                                                 "Prescription (Canada)"))

# Percentile = share of all drugs in g with a strictly lower value.
pct_below <- function(x) 100 * (rank(x, ties.method = "min") - 1) / length(x)

# Count each drug's interactions by severity (columns Major/Moderate/Minor/Unknown).
severity_counts <- function(graph) {
  el  <- as_edgelist(graph)
  sev <- E(graph)$severity
  long <- data.frame(name = c(el[, 1], el[, 2]), severity = c(sev, sev))
  tab <- as.data.frame.matrix(table(long$name, factor(long$severity,
                              levels = c("Major", "Moderate", "Minor", "Unknown"))))
  tab$name <- rownames(tab)
  tab
}

save_csv <- function(df, file) {
  path <- file.path(OUT, file)
  write.csv(df, path, row.names = FALSE)
  message("wrote ", path)
}
