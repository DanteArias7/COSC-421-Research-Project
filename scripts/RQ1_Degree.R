# RQ1_Degree.R
# RQ1: Do OTC drugs have more or fewer interactions than prescription drugs?
#
# Compares OTC drugs with (a) all prescription drugs and (b) prescription drugs sold
# in Canada. (b) is the fair comparison: the 881 prescription drugs not sold in Canada
# come only from DDInter and have far lower degrees, which pulls (a) down.
#
# Output: output/rq1_degree_by_group.csv, output/rq1_tests.csv, output/rq1_boxplot.png

source("scripts/analysis_setup.R")

d <- nodes[nodes$group %in% c("OTC", "Prescription"), ]

summ <- function(x) c(n = length(x), mean = round(mean(x), 1), median = median(x))
by_group <- do.call(rbind, lapply(split(d, d$rx_group), function(s)
  data.frame(group = s$rx_group[1], t(summ(s$degree)),
             median_weighted_degree = median(s$weighted_degree))))
by_all_rx <- data.frame(group = "Prescription (all)",
                        t(summ(d$degree[d$group == "Prescription"])),
                        median_weighted_degree =
                          median(d$weighted_degree[d$group == "Prescription"]))
by_group <- rbind(by_group, by_all_rx)
print(by_group, row.names = FALSE)
save_csv(by_group, "rq1_degree_by_group.csv")

otc     <- d[d$group == "OTC", ]
rx_all  <- d[d$group == "Prescription", ]
rx_can  <- d[d$rx_group == "Prescription (Canada)", ]

test <- function(label, a, b, measure) {
  w <- suppressWarnings(wilcox.test(a[[measure]], b[[measure]]))
  data.frame(comparison = label, measure = measure,
             median_otc = median(a[[measure]]), median_rx = median(b[[measure]]),
             W = unname(w$statistic), p_value = signif(w$p.value, 3))
}
tests <- rbind(
  test("OTC vs Canadian prescription", otc, rx_can, "degree"),
  test("OTC vs Canadian prescription", otc, rx_can, "weighted_degree"),
  test("OTC vs all prescription",      otc, rx_all, "degree"),
  test("OTC vs all prescription",      otc, rx_all, "weighted_degree")
)
print(tests, row.names = FALSE)
save_csv(tests, "rq1_tests.csv")

png(file.path(OUT, "rq1_boxplot.png"), width = 1600, height = 1100, res = 200)
d$rx_group <- factor(d$rx_group, levels = c("OTC", "Prescription (Canada)",
                                            "Prescription (not in Canada)"))
boxplot(degree ~ rx_group, data = d, ylab = "Number of interactions (degree)",
        xlab = "", col = c("#2b7bd6", "grey80", "grey90"),
        main = "Degree of OTC vs prescription drugs")
invisible(dev.off())
message("wrote ", file.path(OUT, "rq1_boxplot.png"))
