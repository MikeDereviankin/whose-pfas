# Step 3. Dimensionality reduction: PCA versus the presentation UMAP.
#
# PCA is a rotation that keeps the directions of largest variance. UMAP builds a
# graph of each sample's nearest neighbours and lays it out so neighbours stay
# together. The UMAP used throughout is the exact 3-D embedding from the conference
# presentation (data/presentation_umap_v5.csv): square-root percent profiles of the
# 43 analytes, 15 neighbours, fixed seed. It is read in, never recomputed.
#
# Both maps are scored on two things a forensic reader needs:
#   local  - trustworthiness and continuity (are a sample's neighbours still its
#            neighbours?), k = 15
#   global - Spearman correlation between all pairwise distances before and after
# A sensitivity grid then shows how much a UMAP of the same input changes with its
# settings, and where the presentation's setting sits.

rank_matrix <- function(D) {
  R <- t(apply(D, 1, function(v) rank(v, ties.method = "first"))) - 1
  diag(R) <- 0
  R
}

trust_cont <- function(Dh, Dl, k = 15) {
  n <- nrow(Dh)
  Rh <- rank_matrix(Dh); Rl <- rank_matrix(Dl)
  Nh <- Rh >= 1 & Rh <= k; Nl <- Rl >= 1 & Rl <= k
  norm <- 2 / (n * k * (2 * n - 3 * k - 1))
  trust <- 1 - norm * sum((Rh - k)[Nl & !Nh])
  cont  <- 1 - norm * sum((Rl - k)[Nh & !Nl])
  c(trust = trust, continuity = cont)
}

embedding_scores <- function(X_high, Y_low, k = 15) {
  Dh <- as.matrix(dist(X_high)); Dl <- as.matrix(dist(Y_low))
  tc <- trust_cont(Dh, Dl, k)
  glob <- cor(Dh[upper.tri(Dh)], Dl[upper.tri(Dl)], method = "spearman")
  local <- mean(tc)
  c(tc, local = local, global = glob, balanced = mean(c(local, glob)))
}

run_umap <- function(X, nn, md, metric, dims = 3) {
  set.seed(SEED)
  umap(X, n_neighbors = nn, min_dist = md, metric = metric, n_components = dims,
       n_threads = 1, n_sgd_threads = 1, init = "spectral", ret_model = FALSE)
}

# settings assumed for the presentation run where the file does not record them
PRES_SETTING <- list(n_neighbors = 15, min_dist = 0.1, metric = "euclidean")

run_dimred <- function(d, X, Xsqrtpct) {
  log_msg("PCA")
  pca <- prcomp(X, center = TRUE, scale. = FALSE)
  ve <- pca$sdev^2 / sum(pca$sdev^2)
  pca2 <- pca$x[, 1:2]; pca3 <- pca$x[, 1:3]
  load <- data.frame(analyte = ANALYTES, family = FAMILY_OF[ANALYTES],
                     PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2])
  write.csv(load, file.path(RES, "03_pca_loadings.csv"), row.names = FALSE)
  write.csv(data.frame(PC = seq_along(ve), var_explained = ve, cumulative = cumsum(ve)),
            file.path(RES, "03_pca_variance.csv"), row.names = FALSE)

  log_msg("presentation UMAP (3-D, square-root percent, 15 neighbours)")
  pres <- read.csv(PRES_UMAP_FILE, check.names = FALSE)
  stopifnot(identical(pres$Sample_ID, d$Sample_ID))
  pres_xyz <- as.matrix(pres[, c("V1", "V2", "V3")])

  # same-area purity: share of each sample's 15 nearest neighbours on the map that
  # come from the same area of the site (the canal mixtures excluded as targets)
  purity <- function(Y, k = 15) {
    lab <- as.character(d$General_Area); nn <- get.knn(Y, k)$nn.index
    keep <- lab != "Canal - Downgradient"
    mean(sapply(which(keep), function(i) mean(lab[nn[i, ]] == lab[i])))
  }
  ps <- prcomp(Xsqrtpct, center = TRUE, scale. = FALSE)
  key_set("pca_sqrtpct_var", (ps$sdev^2 / sum(ps$sdev^2))[1:3])
  maps <- list(`PCA, centred log-ratio (2 components)` = list(X, pca2),
               `PCA, square-root percent (2 components)` = list(Xsqrtpct, ps$x[, 1:2]),
               `PCA, square-root percent (3 components)` = list(Xsqrtpct, ps$x[, 1:3]),
               `UMAP of the site (3-D, square-root percent)` = list(Xsqrtpct, pres_xyz))
  comp <- do.call(rbind, lapply(names(maps), function(n) {
    m <- maps[[n]]
    data.frame(embedding = n, t(embedding_scores(m[[1]], m[[2]])),
               same_area_neighbours = purity(m[[2]]), check.names = FALSE)
  }))
  comp <- rbind(comp, data.frame(embedding = "Reference: full 43-analyte data (square-root percent)",
                                 trust = NA, continuity = NA, local = NA, global = NA, balanced = NA,
                                 same_area_neighbours = purity(Xsqrtpct)))
  write.csv(comp, file.path(RES, "03_embedding_comparison.csv"), row.names = FALSE)
  key_set("pca_var_pc1_pc2", sum(ve[1:2]))
  key_set("pca_var", ve[1:5])
  key_set("embedding_comparison", comp)

  log_msg("UMAP sensitivity grid on the presentation's input (square-root percent)")
  grid <- expand.grid(n_neighbors = c(5, 10, 15, 30, 50, 100),
                      min_dist = c(0.01, 0.1, 0.3, 0.5, 0.8),
                      metric = c("euclidean", "cosine", "manhattan"),
                      stringsAsFactors = FALSE)
  sc <- t(sapply(seq_len(nrow(grid)), function(i)
    embedding_scores(Xsqrtpct, run_umap(Xsqrtpct, grid$n_neighbors[i], grid$min_dist[i],
                                        grid$metric[i]))))
  grid <- cbind(grid, sc)
  write.csv(grid, file.path(RES, "03_umap_sensitivity_grid.csv"), row.names = FALSE)
  is_pres <- grid$n_neighbors == PRES_SETTING$n_neighbors & grid$min_dist == PRES_SETTING$min_dist &
    grid$metric == PRES_SETTING$metric
  key_set("umap_grid_range", range(grid$balanced))
  key_set("umap_grid_presentation_setting", grid[is_pres, ])
  key_set("umap_grid_rank_of_presentation_setting", sum(grid$balanced > grid$balanced[is_pres]) + 1)

  coords <- data.frame(Sample_ID = d$Sample_ID, General_Area = d$General_Area,
                       PC1 = pca2[, 1], PC2 = pca2[, 2],
                       PresV1 = pres_xyz[, 1], PresV2 = pres_xyz[, 2], PresV3 = pres_xyz[, 3])
  write.csv(coords, file.path(RES, "03_coordinates.csv"), row.names = FALSE)

  # ---- figures ------------------------------------------------------------
  save_both(function(t) {
    a <- ggplot(coords, aes(PC1, PC2, colour = General_Area)) + geom_point(size = 1.8, alpha = 0.9) +
      scale_colour_manual(values = area_colours(t), name = NULL, drop = FALSE) +
      labs(x = sprintf("PC1 (%.0f%%)", 100 * ve[1]), y = sprintf("PC2 (%.0f%%)", 100 * ve[2]),
           title = "PCA (centred log-ratio)") + theme_pfas(t) +
      theme(legend.position = "none")
    b <- umap_plot(t, coords, "General_Area", area_colours(t), NULL,
                   "UMAP of the site (V3 by V2)")
    b <- b + guides(colour = guide_legend(nrow = 3, override.aes = list(size = 3))) +
      theme(legend.position = "bottom")
    (a | b) + plot_layout(widths = c(1, 1))
  }, "Fig04_pca_vs_umap", 13, 6.2)


  save_both(function(t) {
    p <- PAL[[t]]
    g <- grid; g$label <- sprintf("%.2f", g$balanced)
    ggplot(g, aes(factor(min_dist), factor(n_neighbors), fill = balanced)) +
      geom_tile(colour = p$bg, linewidth = 0.8) +
      geom_text(aes(label = label), size = 2.6, colour = p$ink) +
      geom_tile(data = g[is_pres, ], colour = p$ink, fill = NA, linewidth = 0.9) +
      facet_wrap(~metric) +
      scale_fill_gradient(low = p$bg, high = p$s[1], name = "Balanced\nscore") +
      labs(x = "min_dist", y = "n_neighbors",
           title = "UMAP sensitivity to neighbours, minimum distance and metric",
           subtitle = "Mean of local and global structure scores; outlined: the setting of the site UMAP") +
      theme_pfas(t) + theme(panel.grid = element_blank())
  }, "Fig05_umap_grid", 11, 4.6)

  save_both(function(t) {
    p <- PAL[[t]]
    v <- data.frame(PC = 1:10, ve = ve[1:10])
    s1 <- ggplot(v, aes(PC, ve * 100)) + geom_col(fill = p$s[1], width = 0.7) +
      geom_text(aes(label = sprintf("%.0f", ve * 100)), vjust = -0.4, size = 3, colour = p$ink2) +
      scale_x_continuous(breaks = 1:10) +
      labs(x = "Principal component", y = "Variance explained (%)", title = "PCA scree") +
      theme_pfas(t)
    top <- load[order(-abs(load$PC1)), ][1:12, ]
    top$analyte <- factor(top$analyte, levels = rev(top$analyte))
    s2 <- ggplot(top, aes(PC1, analyte, fill = family)) + geom_col(width = 0.7) +
      scale_fill_manual(values = family_colours(t), name = NULL) +
      labs(x = "PC1 loading", y = NULL, title = "Largest PC1 loadings") + theme_pfas(t)
    s1 | s2
  }, "Fig06_pca_scree_loadings", 11, 4)

  list(pca = pca, ve = ve, coords = coords, pres = pres_xyz, grid = grid)
}
