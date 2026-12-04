# RQ2_Degree.R
# RQ2: Which OTC drugs have the most interactions, and how severe are they?
#
# For each OTC drug: degree, weighted degree, rank and percentile among all drugs,
# interactions by severity, and the share that are Major. Degree alone overstates
# risk, so the Major count and share are reported beside it.
#
# Output: output/rq2_otc_degree.csv (all 49 OTC drugs, sorted by degree),
#         output/rq2_top_otc.png

source("scripts/analysis_setup.R")

nodes$degree_rank       <- rank(-nodes$degree, ties.method = "min")
nodes$degree_percentile <- round(pct_below(nodes$degree), 1)

sev <- severity_counts(g)
otc <- merge(nodes[nodes$group == "OTC", ], sev, by = "name")
otc$major_share_pct <- round(100 * otc$Major / otc$degree, 1)
otc <- otc[order(-otc$degree), c("name", "atc_group", "degree", "weighted_degree",
                                 "degree_rank", "degree_percentile", "Major",
                                 "Moderate", "Minor", "Unknown", "major_share_pct")]
print(head(otc, 10), row.names = FALSE)
save_csv(otc, "rq2_otc_degree.csv")

cat("\nOTC drugs ranked by number of Major interactions:\n")
print(head(otc[order(-otc$Major), c("name", "degree", "Major", "major_share_pct")], 10),
      row.names = FALSE)
cat("\nOTC drugs with the highest Major share (degree >= 50):\n")
big <- otc[otc$degree >= 50, ]
print(head(big[order(-big$major_share_pct), c("name", "degree", "Major",
                                              "major_share_pct")], 5), row.names = FALSE)

# Figure: top 10 OTC drugs by degree, Major portion highlighted, plus the three
# OTC drugs (degree >= 50, not already in the top 10) with the highest Major share.
top10 <- head(otc, 10)
rest  <- big[!big$name %in% top10$name, ]
fig <- rbind(top10, head(rest[order(-rest$major_share_pct), ], 3))
fig <- fig[rev(seq_len(nrow(fig))), ]
png(file.path(OUT, "rq2_top_otc.png"), width = 1800, height = 1200, res = 200)
par(mar = c(4, 11, 3, 7))
mids <- barplot(fig$degree, horiz = TRUE, names.arg = fig$name, las = 1,
                col = "grey80", border = NA, xlab = "Number of interactions",
                main = "Top OTC drugs: total interactions and Major interactions",
                xlim = c(0, max(fig$degree) * 1.25))
barplot(fig$Major, horiz = TRUE, add = TRUE, col = "#2b7bd6", border = NA, axes = FALSE)
text(fig$degree, mids, sprintf("  %d Major (%.1f%%)", fig$Major, fig$major_share_pct),
     pos = 4, cex = 0.7, xpd = TRUE)
invisible(dev.off())
message("wrote ", file.path(OUT, "rq2_top_otc.png"))
