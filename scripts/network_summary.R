# network_summary.R
# Basic structure of the network: is it dense, clustered, small-world? Who are the
# hubs? Computed for the full network and the Major-only network.
#
# Output: output/network_summary.csv, output/top10_degree.csv,
#         output/degree_distribution.png

source("scripts/analysis_setup.R")

summarise_graph <- function(graph) {
  n <- vcount(graph); m <- ecount(graph); k <- degree(graph)
  ok_atc <- has_atc(V(graph)$atc_group)
  g_atc  <- induced_subgraph(graph, which(ok_atc))
  is_otc <- as.integer(V(graph)$group == "OTC") + 1L
  c(
    nodes                       = n,
    edges                       = m,
    otc_drugs                   = sum(V(graph)$group == "OTC"),
    density                     = edge_density(graph),
    average_degree              = mean(k),
    median_degree               = median(k),
    max_degree                  = max(k),
    average_weighted_degree     = mean(strength(graph, weights = E(graph)$weight)),
    # Clustering: in a random graph of the same density it would equal the density.
    global_clustering           = transitivity(graph, type = "global"),
    average_local_clustering    = transitivity(graph, type = "average"),
    clustering_over_random      = transitivity(graph, type = "global") / edge_density(graph),
    average_path_length         = mean_distance(graph, weights = NA),
    diameter                    = diameter(graph, weights = NA),
    degree_assortativity        = assortativity_degree(graph),
    otc_vs_rx_assortativity     = assortativity_nominal(graph, is_otc),
    atc_assortativity           = assortativity_nominal(
                                    g_atc, as.integer(factor(V(g_atc)$atc_group)))
  )
}

full  <- summarise_graph(g)
major <- summarise_graph(g_major)
# Round measures to 4 significant figures, but keep counts exact (signif would
# turn 234,959 edges into 235,000).
counts <- c("nodes", "edges", "otc_drugs", "max_degree", "diameter")
round_measures <- function(x) {
  keep <- names(x) %in% counts
  x[!keep] <- signif(x[!keep], 4)
  x
}
summary_tab <- data.frame(measure = names(full),
                          full_network = round_measures(full),
                          major_only   = round_measures(major), row.names = NULL)
print(summary_tab, row.names = FALSE)
save_csv(summary_tab, "network_summary.csv")

top10 <- head(nodes[order(-nodes$degree), c("name", "group", "atc_group",
                                            "degree", "weighted_degree")], 10)
print(top10, row.names = FALSE)
save_csv(top10, "top10_degree.csv")

# Degree distribution, cumulative (log-log): share of drugs with degree >= k.
# A power law (scale-free network) would be a straight line; a curve that drops
# off sharply at high degree means hubs are capped rather than scale-free.
png(file.path(OUT, "degree_distribution.png"), width = 1600, height = 1100, res = 200)
plot_ccdf <- function(graph, col, add = FALSE) {
  k <- sort(unique(degree(graph)))
  share <- vapply(k, function(x) mean(degree(graph) >= x), numeric(1))
  if (add) lines(k, share, col = col, lwd = 2)
  else plot(k, share, log = "xy", type = "l", lwd = 2, col = col,
            xlab = "Degree k (log scale)", ylab = "Share of drugs with degree >= k (log)",
            main = "Cumulative degree distribution", xlim = c(1, 1000))
}
plot_ccdf(g, "grey40")
plot_ccdf(g_major, "#2b7bd6", add = TRUE)
legend("bottomleft", c("All interactions", "Major only"), lwd = 2,
       col = c("grey40", "#2b7bd6"), bty = "n")
invisible(dev.off())
message("wrote ", file.path(OUT, "degree_distribution.png"))
