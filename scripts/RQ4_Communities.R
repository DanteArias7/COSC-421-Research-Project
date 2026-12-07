# RQ4_Communities.R
# RQ4: Do drugs form communities that match their ATC therapeutic groups, and where
# do OTC drugs fall?
#
# Louvain community detection (severity weights) on the full network and on the
# Major-only network. Louvain is random, so each network is run with seeds 1-20 and
# the run with the highest modularity is reported (ties: lowest seed); every run is
# kept in rq4_seed_stability.csv so the reported result sits next to its range.
# Louvain is agglomerative: it merges drugs into communities, then communities into
# larger ones, so it also builds a hierarchy (cluster_louvain()$memberships holds the
# levels); the reported partition is the top level.
#
# Robustness rows: resolution 1.5; the full network without Unknown-severity edges
# (which carry weight 1 like Minor ones); and Walktrap (random walks of 4 steps, Pons
# & Latapy 2005), which builds a dendrogram that igraph cuts where modularity is
# highest. Walktrap leaves many single-drug communities, which raises NMI, so ARI and
# the number of communities with >= 10 drugs are reported next to it. Each robustness
# row is also compared with the main Louvain partition of the same network.
# Edge betweenness (Girvan-Newman) is not used: it costs about m^2 * n steps, roughly
# 2.4e12 on the Major-only network and 44 times that on the full network.
#
# Communities are compared with ATC groups only on drugs that have an ATC group
# (NMI and adjusted Rand index). A shuffled-label baseline shows what NMI a partition
# of the same sizes gets by chance. Within a community, an ATC group's enrichment is
# its share of the community's drugs that have an ATC group, divided by its share of
# all drugs in the network that have one, so large groups (L = 243 drugs, N = 171 in
# the full network) do not look dominant just because they are large.
#
# A group is "clear" in a community if it has >= MIN_TOP_N drugs, is over-represented,
# and has a share >= CLEAR_SHARE or enrichment >= CLEAR_ENRICH. A community is named
# after its largest over-represented group if that group is clear, otherwise it is
# "mixed". A community can hold more than one clear group (e.g. antacids in a blood
# community), and a mixed one can hold a smaller clear group. So each OTC drug is:
#   label group        its own group is the community's label
#   other clear group  its own group is clear there, but is not the label
#   cross-system       its own group is not clear, and the community has a label
#   mixed community    its own group is not clear, and the community is mixed
# (Naming a community after its largest clear group instead would mislabel it: full
# community 1, 702 drugs, would become "Musculo-skeletal" on a 6.6% share.)
#
# Note: each drug has ONE ATC group (its most common code among single-ingredient
# Canadian products, see 02_clean_dpd.R), so a drug used across body systems can look
# "out of place" in a community because of which code it was given.
#
# Output: output/rq4_communities_summary.csv  one row per network x method x resolution
#         output/rq4_seed_stability.csv       every Louvain run (20 seeds per network)
#         output/rq4_community_atc.csv        community x ATC group counts, enrichment, label
#         output/rq4_otc_communities.csv      each OTC drug's community and its ATC fit
#         output/rq4_network_communities.png  Fig. 5: OTC Major interactions by community

source("scripts/analysis_setup.R")

SEEDS     <- 1:20   # Louvain runs per network; the highest-modularity run is reported
N_SHUFFLE <- 200    # shuffled-label runs for the chance NMI baseline
MIN_TOP_N <- 5      # an ATC group needs >= this many drugs in a community to name it
CLEAR_SHARE  <- 0.4 # ...and a share of at least this,
CLEAR_ENRICH <- 2   # ...or an enrichment of at least this; otherwise "mixed"
MIN_REPORT_SIZE <- 10   # communities at least this big are counted separately

# Full network without Unknown-severity edges (sensitivity check).
g_known <- subgraph.edges(g, E(g)[severity != "Unknown"], delete.vertices = TRUE)

# ---- Helpers ------------------------------------------------------------------

# Communities are renumbered by size (1 = largest; ties: the one whose first drug
# comes first), because the algorithms' own numbering is arbitrary.
renumber <- function(m) {
  sizes <- tabulate(m)
  ord <- order(-sizes, match(seq_along(sizes), m))
  match(m, ord)
}

run_louvain <- function(graph, seed, res = 1) {
  set.seed(seed)
  renumber(membership(cluster_louvain(graph, weights = E(graph)$weight, resolution = res)))
}

# Walktrap is deterministic; membership() cuts its dendrogram at maximum modularity.
run_walktrap <- function(graph) {
  renumber(membership(cluster_walktrap(graph, weights = E(graph)$weight, steps = 4)))
}

atc_index <- function(graph) {
  a <- has_atc(V(graph)$atc_group)
  list(keep = a, atc = as.integer(factor(V(graph)$atc_group[a])))
}

# Modularity at resolution 1 (comparable across runs) and at the run's resolution
# (what Louvain maximised), plus agreement with ATC groups on drugs that have one.
score <- function(graph, memb, res = 1) {
  ai <- atc_index(graph)
  w  <- E(graph)$weight
  data.frame(
    n_communities = max(memb),
    modularity    = round(modularity(graph, memb, weights = w), 4),
    modularity_at_resolution = round(modularity(graph, memb, weights = w,
                                                resolution = res), 4),
    nmi = round(compare(memb[ai$keep], ai$atc, method = "nmi"), 4),
    ari = round(compare(memb[ai$keep], ai$atc, method = "adjusted.rand"), 4)
  )
}

# Every seed's run; returns the stability table and the best partition.
best_partition <- function(graph, res = 1) {
  runs  <- lapply(SEEDS, function(s) run_louvain(graph, s, res))
  stats <- do.call(rbind, lapply(runs, function(m) score(graph, m, res)))
  stats <- cbind(seed = SEEDS, stats)
  best  <- which.max(stats$modularity_at_resolution)   # first max = lowest seed
  list(memb = runs[[best]], seed = SEEDS[best], stats = stats)
}

# NMI of the same partition against shuffled ATC labels.
shuffle_baseline <- function(graph, memb) {
  ai  <- atc_index(graph)
  obs <- compare(memb[ai$keep], ai$atc, method = "nmi")
  set.seed(421)
  sh <- replicate(N_SHUFFLE, compare(memb[ai$keep], sample(ai$atc), method = "nmi"))
  # The p-value can be no smaller than 1 / (N_SHUFFLE + 1): report it as an upper
  # bound together with the number of shuffles that reached the observed NMI.
  data.frame(
    nmi_shuffled_mean    = round(mean(sh), 4),
    nmi_shuffled_p95     = round(unname(quantile(sh, 0.95)), 4),
    shuffles_at_or_above = sum(sh >= obs),
    nmi_p_value          = round((1 + sum(sh >= obs)) / (N_SHUFFLE + 1), 4)
  )
}

# Agreement with the main Louvain partition, on the drugs both graphs contain.
agreement <- function(graph, memb, main_graph, main_memb) {
  i  <- match(V(graph)$name, V(main_graph)$name)
  ok <- !is.na(i)
  data.frame(nmi_vs_main = round(compare(memb[ok], main_memb[i[ok]], method = "nmi"), 4),
             ari_vs_main = round(compare(memb[ok], main_memb[i[ok]],
                                         method = "adjusted.rand"), 4))
}

# ---- Run the community detection --------------------------------------------------
# The two main runs come first: the robustness rows are compared with them.

runs <- list(
  list(network = "full",              method = "louvain",  graph = g,       res = 1,   main = "full"),
  list(network = "major",             method = "louvain",  graph = g_major, res = 1,   main = "major"),
  list(network = "full",              method = "louvain",  graph = g,       res = 1.5, main = "full"),
  list(network = "major",             method = "louvain",  graph = g_major, res = 1.5, main = "major"),
  list(network = "full (no Unknown)", method = "louvain",  graph = g_known, res = 1,   main = "full"),
  list(network = "full",              method = "walktrap", graph = g,       res = NA,  main = "full"),
  list(network = "major",             method = "walktrap", graph = g_major, res = NA,  main = "major")
)
main_graphs <- list(full = g, major = g_major)

summary_rows <- list()
stability    <- list()
partitions   <- list()   # the main (Louvain, resolution 1) partitions of g and g_major
for (r in runs) {
  if (r$method == "louvain") {
    bp   <- best_partition(r$graph, r$res)
    memb <- bp$memb
    seed <- bp$seed
  } else {
    memb <- run_walktrap(r$graph)
    seed <- NA
  }
  is_main <- r$method == "louvain" && r$res == 1 && r$network %in% names(main_graphs)
  if (is_main) {
    stability[[r$network]]  <- cbind(network = r$network, bp$stats)
    partitions[[r$network]] <- memb
  }
  res  <- if (is.na(r$res)) 1 else r$res
  ai   <- atc_index(r$graph)
  is_otc <- V(r$graph)$group == "OTC"
  sizes  <- tabulate(memb)
  agree  <- if (is_main) data.frame(nmi_vs_main = NA, ari_vs_main = NA) else
    agreement(r$graph, memb, main_graphs[[r$main]], partitions[[r$main]])
  summary_rows[[length(summary_rows) + 1]] <- cbind(
    data.frame(network = r$network, method = r$method, resolution = r$res, seed = seed,
               drugs = vcount(r$graph), edges = ecount(r$graph)),
    score(r$graph, memb, res),
    data.frame(communities_10plus = sum(sizes >= MIN_REPORT_SIZE),
               drugs_in_10plus    = sum(sizes[sizes >= MIN_REPORT_SIZE])),
    shuffle_baseline(r$graph, memb),
    agree,
    data.frame(drugs_compared   = sum(ai$keep),
               otc_drugs        = sum(is_otc),
               communities_with_otc = length(unique(memb[is_otc])),
               sizes            = paste(sizes, collapse = ";"))
  )
}
summary_df <- do.call(rbind, summary_rows)
stab_df    <- do.call(rbind, stability)
rownames(stab_df) <- NULL

# ---- Community x ATC group --------------------------------------------------------

atc_names <- unique(data.frame(atc_group = V(g)$atc_group, atc_group_name = V(g)$atc_group_name,
                               stringsAsFactors = FALSE))
atc_names <- atc_names[has_atc(atc_names$atc_group), ]

community_atc <- function(graph, memb, network) {
  atc <- V(graph)$atc_group
  a   <- has_atc(atc)
  k   <- max(memb)
  overall <- table(atc[a]) / sum(a)
  df <- as.data.frame(table(community = memb[a], atc_group = atc[a]),
                      stringsAsFactors = FALSE)
  df <- df[df$Freq > 0, ]
  names(df)[names(df) == "Freq"] <- "drugs"
  df$community <- as.integer(df$community)
  n_atc <- tabulate(memb[a], nbins = k)
  size  <- tabulate(memb, nbins = k)
  df$share      <- round(df$drugs / n_atc[df$community], 4)
  df$enrichment <- round(df$share / as.numeric(overall[df$atc_group]), 3)
  df$community_size      <- size[df$community]
  df$community_no_atc_share <- round(1 - n_atc[df$community] / size[df$community], 4)
  df$community_otc       <- tabulate(memb[V(graph)$group == "OTC"], nbins = k)[df$community]
  # Top group: the largest group that is over-represented (enrichment > 1) with at
  # least MIN_TOP_N drugs (ties: more enriched, then alphabetical). Ranking by
  # enrichment alone picks tiny groups; ranking by size alone picks L and N.
  df$top_group <- FALSE
  for (cm in unique(df$community)) {
    i <- which(df$community == cm & df$drugs >= MIN_TOP_N & df$enrichment > 1)
    if (length(i)) {
      i <- i[order(-df$drugs[i], -df$enrichment[i], df$atc_group[i])][1]
      df$top_group[i] <- TRUE
    }
  }
  # A clear group marks its community: enough drugs, over-represented, and either a
  # large share or a strong enrichment. A community is named after its top group only
  # if that group is clear; otherwise it is "mixed".
  df$clear_group <- df$drugs >= MIN_TOP_N & df$enrichment > 1 &
                    (df$share >= CLEAR_SHARE | df$enrichment >= CLEAR_ENRICH)
  df <- merge(df, atc_names, by = "atc_group", sort = FALSE)
  named <- df[df$top_group & df$clear_group, ]
  df$community_label <- ifelse(df$community %in% named$community,
                               named$atc_group_name[match(df$community, named$community)],
                               "mixed")
  df <- cbind(network = network, df)
  df[order(df$community, -df$drugs, df$atc_group),
     c("network", "community", "community_label", "community_size",
       "community_no_atc_share", "community_otc", "atc_group", "atc_group_name", "drugs",
       "share", "enrichment", "top_group", "clear_group")]
}

graphs   <- list(full = g, major = g_major)
catc     <- lapply(names(graphs), function(n) community_atc(graphs[[n]], partitions[[n]], n))
catc_df  <- do.call(rbind, catc)
rownames(catc_df) <- NULL

# ---- OTC drugs ----------------------------------------------------------------------

otc_communities <- function(graph, memb, network, ca) {
  is_otc <- V(graph)$group == "OTC"
  df <- data.frame(network = network, name = V(graph)$name[is_otc],
                   atc_group = V(graph)$atc_group[is_otc], community = memb[is_otc],
                   stringsAsFactors = FALSE)
  df$community_size <- tabulate(memb)[df$community]
  df$otc_in_community <- tabulate(memb[is_otc], nbins = max(memb))[df$community]
  top <- ca[ca$top_group, c("community", "atc_group", "atc_group_name", "share",
                            "enrichment")]
  names(top) <- c("community", "community_top_group", "community_top_group_name",
                  "top_group_share", "top_group_enrichment")
  df <- merge(df, top, by = "community", all.x = TRUE)
  labels <- unique(ca[, c("community", "community_label")])
  df <- merge(df, labels, by = "community", all.x = TRUE)
  own <- ca[, c("community", "atc_group", "share", "enrichment", "clear_group")]
  names(own) <- c("community", "atc_group", "own_group_share", "own_group_enrichment",
                  "own_group_clear")
  df <- merge(df, own, by = c("community", "atc_group"), all.x = TRUE)
  # Every OTC drug has an ATC group and counts towards its own community's table,
  # so its own-group row always exists (checked below).
  is_label <- df$community_label != "mixed" & df$atc_group == df$community_top_group
  df$fit <- ifelse(is_label, "label group",
            ifelse(df$own_group_clear, "other clear group",
            ifelse(df$community_label == "mixed", "mixed community", "cross-system")))
  df[order(df$community, df$name),
     c("network", "name", "atc_group", "community", "community_size", "otc_in_community",
       "community_label", "community_top_group", "community_top_group_name",
       "top_group_share", "top_group_enrichment",
       "own_group_share", "own_group_enrichment", "own_group_clear", "fit")]
}

otc_df <- do.call(rbind, lapply(seq_along(graphs), function(i)
  otc_communities(graphs[[i]], partitions[[names(graphs)[i]]], names(graphs)[i], catc[[i]])))
rownames(otc_df) <- NULL
stopifnot(!anyNA(otc_df$own_group_share), !anyNA(otc_df$community_label))

save_csv(summary_df, "rq4_communities_summary.csv")
save_csv(stab_df,    "rq4_seed_stability.csv")
save_csv(catc_df,    "rq4_community_atc.csv")
save_csv(otc_df,     "rq4_otc_communities.csv")

# ---- Console summary (numbers for slide 13) -----------------------------------------

run_name <- with(summary_df, ifelse(method == "louvain",
  sprintf("%s, Louvain res %.1f", network, resolution), sprintf("%s, Walktrap", network)))

cat("\nCommunities (Louvain: best of", length(SEEDS), "seeds by modularity):\n")
print(cbind(run = run_name,
            summary_df[, c("seed", "n_communities", "communities_10plus", "modularity",
                           "modularity_at_resolution", "nmi", "ari", "nmi_vs_main",
                           "ari_vs_main", "communities_with_otc")]),
      row.names = FALSE)

cat("\nNMI against chance (", N_SHUFFLE, " shuffles of the ATC labels):\n", sep = "")
for (i in seq_len(nrow(summary_df))) {
  s <- summary_df[i, ]
  p <- if (s$shuffles_at_or_above == 0) sprintf("p <= %.3f", 1 / (N_SHUFFLE + 1)) else
    sprintf("p = %.3f", s$nmi_p_value)
  cat(sprintf("  %-32s NMI %.3f vs chance %.3f (95th pct %.3f): %s (%d of %d shuffles reached it)\n",
              run_name[i], s$nmi, s$nmi_shuffled_mean, s$nmi_shuffled_p95, p,
              s$shuffles_at_or_above, N_SHUFFLE))
}

cat("\nCommunity sizes (Louvain; Walktrap: communities with >= ", MIN_REPORT_SIZE,
    " drugs):\n", sep = "")
for (i in seq_len(nrow(summary_df))) {
  sz <- as.integer(strsplit(summary_df$sizes[i], ";")[[1]])
  if (summary_df$method[i] == "walktrap")
    cat(sprintf("  %-32s %s (+ %d smaller, %d of them single drugs)\n", run_name[i],
                paste(sz[sz >= MIN_REPORT_SIZE], collapse = ", "),
                sum(sz < MIN_REPORT_SIZE), sum(sz == 1)))
  else cat(sprintf("  %-32s %s\n", run_name[i], paste(sz, collapse = ", ")))
}

cat("\nRange over seeds", min(SEEDS), "-", max(SEEDS), "(resolution 1):\n")
for (n in names(stability)) {
  s <- stability[[n]]
  cat(sprintf("  %-5s communities %d-%d, modularity %.3f-%.3f, NMI %.3f-%.3f, ARI %.3f-%.3f\n",
              n, min(s$n_communities), max(s$n_communities), min(s$modularity),
              max(s$modularity), min(s$nmi), max(s$nmi), min(s$ari), max(s$ari)))
}

cat(sprintf(paste0("\nCommunities (main Louvain runs) and their largest over-represented ",
                   "ATC group;\nnamed only if share >= %.1f or enrichment >= %g, else mixed:\n"),
            CLEAR_SHARE, CLEAR_ENRICH))
tops <- catc_df[catc_df$top_group, ]
print(tops[, c("network", "community", "community_label", "community_size", "community_otc",
               "atc_group", "drugs", "share", "enrichment")], row.names = FALSE)

cat("\nOTC drugs by fit with their community:\n")
print(table(otc_df$network, factor(otc_df$fit,
                                   levels = c("label group", "other clear group",
                                              "cross-system", "mixed community"))))
cat("\nCross-system OTC drugs (community clearly marked by another ATC group):\n")
print(otc_df[otc_df$fit == "cross-system",
             c("network", "name", "atc_group", "community", "community_label",
               "own_group_share", "own_group_enrichment")], row.names = FALSE)

# ---- Fig. 5: OTC Major interactions coloured by Major-only community -----------------
# Same subgraph and layout method as network_figure.R (slide 9): Major interactions
# that involve at least one OTC drug, Kamada-Kawai layout with seed 42. (The exact
# node positions depend on the igraph build, so they can differ between machines.)

otc_names <- V(g)$name[V(g)$group == "OTC"]
el <- as_edgelist(g)
keep <- E(g)$severity == "Major" & (el[, 1] %in% otc_names | el[, 2] %in% otc_names)
h <- subgraph.edges(g, E(g)[keep], delete.vertices = TRUE)
stopifnot(all(V(h)$name %in% V(g_major)$name))

is_otc <- V(h)$name %in% otc_names
k      <- degree(h)
comm_h <- partitions$major[match(V(h)$name, V(g_major)$name)]

# Colour the 4 communities that hold the most OTC drugs (ties: larger community, then
# lower number); the rest are grey. Only 4 colours: this palette passed the colour-blind
# separation check for all pairs on the cream background, and 5 or 6 hues did not.
# No blue, because blue means OTC in the other figures.
PAL     <- c("#ec4647", "#00b894", "#6a4ce2", "#f2a600")
otc_cnt <- tabulate(partitions$major[V(g_major)$group == "OTC"], nbins = max(partitions$major))
size_m  <- tabulate(partitions$major)
ids     <- seq_along(otc_cnt)
shown   <- ids[order(-otc_cnt, -size_m, ids)][seq_along(PAL)]
col_of  <- function(cm) ifelse(cm %in% shown, PAL[match(cm, shown)], "grey72")

V(h)$color       <- col_of(comm_h)
V(h)$frame.color <- ifelse(is_otc, "#12355e", NA)
V(h)$size        <- ifelse(is_otc, 2.5 + 0.75 * sqrt(k), 0.8 + 0.5 * sqrt(k))
V(h)$label       <- NA
E(h)$color       <- adjustcolor("grey45", alpha.f = 0.18)
E(h)$width       <- 0.5

# Labels: the 10 OTC drugs with the most Major interactions, as on slide 9.
top_otc <- names(sort(k[is_otc], decreasing = TRUE))[1:10]
lab <- ifelse(V(h)$name %in% top_otc, sub(" \\(.*\\)$", "", V(h)$name), NA)
# Ibuprofen and naproxen share almost the same partners, so their nodes overlap: one
# combined label. Only valid while both are among the labelled drugs.
stopifnot(all(c("Ibuprofen", "Naproxen") %in% top_otc))
lab[V(h)$name == "Ibuprofen"] <- "Ibuprofen & naproxen"
lab[V(h)$name == "Naproxen"]  <- NA

set.seed(42)
lay <- norm_coords(layout_with_kk(h), -1, 1, -1, 1)

top_major <- catc_df[catc_df$network == "major" & catc_df$top_group, ]
cat_major <- catc_df[catc_df$network == "major", ]
short_name <- function(x) sub(" system$", "", sub(" (and|for) .*$", "", x))   # e.g. "Genito-urinary"
# Named community: its label group. Mixed community: its largest over-represented group,
# plus any smaller group that is clear there.
legend_name <- function(cm) {
  t <- top_major[top_major$community == cm, ]
  extra <- cat_major[cat_major$community == cm & cat_major$clear_group & !cat_major$top_group, ]
  extra_txt <- if (nrow(extra)) paste0("; ", paste(sprintf("%s %.1fx", short_name(extra$atc_group_name),
                                                           extra$enrichment), collapse = ", ")) else ""
  txt <- if (!nrow(t)) "mixed" else if (t$clear_group)
    sprintf("%s (%.0f%%, %.1fx)", t$atc_group_name, 100 * t$share, t$enrichment) else
    sprintf("mixed (largest %s %.0f%%, %.1fx%s)", short_name(t$atc_group_name),
            100 * t$share, t$enrichment, extra_txt)
  sprintf("Community %d, %d OTC: %s", cm, otc_cnt[cm], txt)
}

# Place each label next to its node without covering other labels or large nodes
# (biggest node first; first free spot among 12 candidate positions). Nodes are
# treated as squares around their circles.
place_labels <- function(xy, r, labels, obstacle, cex, font) {
  w  <- strwidth(labels, cex = cex, font = font) / 2 + 0.01
  hh <- strheight("Ag", cex = cex, font = font) / 2 + 0.008
  ob    <- which(obstacle)
  boxes <- cbind(xy[ob, 1] - r[ob], xy[ob, 1] + r[ob], xy[ob, 2] - r[ob], xy[ob, 2] + r[ob])
  owner <- ob                              # which node each box belongs to
  out <- matrix(NA_real_, length(labels), 2)
  for (i in order(-r)) {
    if (is.na(labels[i])) next
    d <- r[i] + 0.012
    cand <- rbind(c(0, d + hh), c(0, -d - hh), c(d + w[i], 0), c(-d - w[i], 0),
                  c(d + w[i], d + hh), c(-d - w[i], d + hh),
                  c(d + w[i], -d - hh), c(-d - w[i], -d - hh),
                  c(0, d + 3 * hh), c(0, -d - 3 * hh),
                  c(0, d + 5 * hh), c(0, -d - 5 * hh))
    others <- boxes[owner != i, , drop = FALSE]   # a label may touch its own node
    pick <- cand[1, ]
    for (j in seq_len(nrow(cand))) {
      p <- xy[i, ] + cand[j, ]
      b <- c(p[1] - w[i], p[1] + w[i], p[2] - hh, p[2] + hh)
      hit <- b[1] < others[, 2] & b[2] > others[, 1] & b[3] < others[, 4] & b[4] > others[, 3]
      if (!any(hit)) { pick <- cand[j, ]; break }
    }
    out[i, ] <- xy[i, ] + pick
    boxes <- rbind(boxes, c(out[i, 1] - w[i], out[i, 1] + w[i],
                            out[i, 2] - hh, out[i, 2] + hh))
    owner <- c(owner, 0L)                  # label boxes belong to no node
  }
  list(xy = out, w = w, hh = hh)
}

png(file.path(OUT, "rq4_network_communities.png"), width = 2400, height = 1800, res = 200,
    bg = "#f5f2eb")
par(mar = c(0, 0, 2, 0), family = "sans")
ord <- order(is_otc)   # draw OTC drugs last, on top of the others
h <- permute(h, match(seq_len(vcount(h)), ord)); lay <- lay[ord, ]; lab <- lab[ord]
plot(h, layout = lay, rescale = FALSE, xlim = c(-1.05, 1.05), ylim = c(-1.1, 1.05))
radius <- V(h)$size / 200
pl <- place_labels(lay, radius, lab, obstacle = V(h)$name %in% otc_names,
                   cex = 0.8, font = 2)
has_lab <- !is.na(lab)
rect(pl$xy[has_lab, 1] - pl$w[has_lab], pl$xy[has_lab, 2] - pl$hh,
     pl$xy[has_lab, 1] + pl$w[has_lab], pl$xy[has_lab, 2] + pl$hh,
     col = adjustcolor("#f5f2eb", alpha.f = 0.8), border = NA)
text(pl$xy[has_lab, 1], pl$xy[has_lab, 2], lab[has_lab], cex = 0.8, font = 2,
     col = "#12355e")
title(sprintf("Major interactions of OTC drugs, coloured by Louvain community (%d communities in the Major-only network)",
              max(partitions$major)), cex.main = 0.95)
legend("bottomright", bty = "n", cex = 0.8, inset = c(0.01, 0.04),
       title = "Community: ATC group that marks it (share, enrichment)", title.adj = 0,
       legend = c(sapply(shown, legend_name),
                  sprintf("Other communities, %d OTC", sum(otc_cnt[-shown])),
                  "OTC drug (dark outline)"),
       pch = c(rep(16, length(shown) + 1), 21),
       col = c(PAL, "grey72", "#12355e"), pt.bg = c(rep(NA, length(shown) + 1), "grey90"),
       pt.cex = c(rep(1.6, length(shown) + 1), 1.8), pt.lwd = c(rep(1, length(shown) + 1), 1.5))
mtext(sprintf(paste0("Mixed: the community's largest over-represented ATC group reaches ",
                     "neither %.0f%% of it nor %gx its share of all drugs; smaller groups ",
                     "listed after it do."),
              100 * CLEAR_SHARE, CLEAR_ENRICH),
      side = 1, line = -1.2, adj = 0.98, cex = 0.7, col = "grey30")
invisible(dev.off())
message("wrote ", file.path(OUT, "rq4_network_communities.png"))
