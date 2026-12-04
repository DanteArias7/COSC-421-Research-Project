# RQ3_Centrality.R
# RQ3: Are the highest-degree OTC drugs also the most central by eigenvector
# centrality and PageRank? Does the answer change if only Major interactions count?
#
# Degree counts a drug's interactions. Eigenvector centrality and PageRank also
# reward interacting with drugs that are themselves highly connected. Strength,
# eigenvector centrality and PageRank use severity weights; in the Major-only network
# every edge has weight 3, so there they are effectively unweighted (strength =
# 3 x degree). Run on the full network and on the Major-only network; betweenness
# (unweighted) is added for the Major-only network, where it is cheap and meaningful.
#
# Output: output/rq3_otc_centrality.csv     OTC drugs, scores and ranks
#         output/rq3_rank_correlations.csv  Spearman correlations between measures
#         output/rq3_rank_compare.png       degree rank vs PageRank rank, OTC drugs

source("scripts/analysis_setup.R")

centralities <- function(graph, suffix, betweenness = FALSE) {
  w <- E(graph)$weight
  out <- data.frame(
    name     = V(graph)$name,
    degree   = degree(graph),
    strength = strength(graph, weights = w),
    eigen    = eigen_centrality(graph, weights = w)$vector,
    pagerank = page_rank(graph, weights = w)$vector,
    row.names = NULL
  )
  if (betweenness) out$betweenness <- betweenness(graph, weights = NA, normalized = TRUE)
  measures <- setdiff(names(out), "name")
  # Rank among ALL drugs in that network (1 = most central). Scores are rounded to
  # 8 significant figures first, so floating-point noise in the eigenvector solver
  # cannot break ties differently from run to run.
  for (m in measures) out[[paste0(m, "_rank")]] <- rank(-signif(out[[m]], 8),
                                                        ties.method = "min")
  names(out)[-1] <- paste0(names(out)[-1], "_", suffix)
  out
}

c_full  <- centralities(g, "full")
c_major <- centralities(g_major, "major", betweenness = TRUE)
all_c   <- merge(c_full, c_major, by = "name", all.x = TRUE)
all_c   <- merge(nodes[, c("name", "group", "atc_group")], all_c, by = "name")

# ---- Agreement between measures (Spearman rank correlation) -------------------
spear <- function(df, a, b) {
  ok <- complete.cases(df[, c(a, b)])
  round(cor(df[[a]][ok], df[[b]][ok], method = "spearman"), 3)
}
pairs <- list(c("degree", "strength"), c("degree", "eigen"), c("degree", "pagerank"),
              c("eigen", "pagerank"))
cor_rows <- list()
for (net in c("full", "major")) for (who in c("All drugs", "OTC drugs")) {
  df <- if (who == "OTC drugs") all_c[all_c$group == "OTC", ] else all_c
  for (p in pairs) cor_rows[[length(cor_rows) + 1]] <- data.frame(
    network = net, drugs = who, measures = paste(p, collapse = " vs "),
    spearman = spear(df, paste0(p[1], "_", net), paste0(p[2], "_", net)))
}
cors <- do.call(rbind, cor_rows)
print(cors, row.names = FALSE)
save_csv(cors, "rq3_rank_correlations.csv")

# ---- OTC table ------------------------------------------------------------------
otc <- all_c[all_c$group == "OTC", ]
otc$pagerank_minus_degree_rank_full  <- otc$pagerank_rank_full  - otc$degree_rank_full
otc$pagerank_minus_degree_rank_major <- otc$pagerank_rank_major - otc$degree_rank_major
otc <- otc[order(otc$degree_rank_full), ]
num <- vapply(otc, is.numeric, logical(1))
otc[num] <- lapply(otc[num], function(x) signif(x, 4))
save_csv(otc, "rq3_otc_centrality.csv")

show <- c("name", "degree_rank_full", "eigen_rank_full", "pagerank_rank_full",
          "degree_rank_major", "eigen_rank_major", "pagerank_rank_major",
          "betweenness_rank_major")
cat("\nOTC drugs: rank among all drugs (1 = most central). NA = no Major interactions.\n")
print(head(otc[, show], 15), row.names = FALSE)
cat(sprintf("\nOTC drugs in the Major-only network: %d of %d (network: %d drugs, %d edges)\n",
            sum(!is.na(otc$degree_rank_major)), nrow(otc), vcount(g_major), ecount(g_major)))
cat("\nTop 10 OTC drugs by PageRank in the Major-only network:\n")
print(head(otc[order(otc$pagerank_rank_major), c("name", "degree_rank_full",
           "pagerank_rank_major", "degree_major")], 10), row.names = FALSE)

# ---- Figure: degree rank vs PageRank rank, OTC drugs, both networks ----------------
png(file.path(OUT, "rq3_rank_compare.png"), width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (net in c("full", "major")) {
  x <- otc[[paste0("degree_rank_", net)]]; y <- otc[[paste0("pagerank_rank_", net)]]
  ok <- !is.na(x)
  lim <- c(1, max(c(x, y), na.rm = TRUE))
  plot(x[ok], y[ok], log = "xy", pch = 16, col = "#2b7bd6", xlim = lim, ylim = lim,
       xlab = "Degree rank (log)", ylab = "PageRank rank (log)",
       main = if (net == "full") "All interactions" else "Major interactions only")
  abline(0, 1, col = "grey60", lty = 2)
  # Label the 5 highest-degree OTC drugs and any whose rank moves 3x or more;
  # cycle label sides (in order of PageRank rank) so close points don't collide.
  lab <- which(ok & (rank(x, na.last = "keep") <= 5 | abs(log(y / x)) > log(3)))
  lab <- lab[order(y[lab])]
  text(x[lab], y[lab], otc$name[lab], cex = 0.55,
       pos = rep(if (net == "full") c(4, 2) else c(4, 2, 1, 3), length.out = length(lab)))
}
invisible(dev.off())
message("wrote ", file.path(OUT, "rq3_rank_compare.png"))
