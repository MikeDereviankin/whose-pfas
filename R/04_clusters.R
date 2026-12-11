# Steps 4-5. The number of end-members from the Raiche non-graphical scree tests,
# and K-means with that number of clusters, compared with where samples were taken.

raiche_endmembers <- function(X) {
  # Raiche et al. non-graphical solutions to Cattell's scree test (nFactors):
  # optimal coordinates (OC), acceleration factor (AF), parallel analysis (PA) and
  # the Kaiser rule, on the eigenvalues of the analyte correlation matrix.
  ev <- eigen(cor(X), symmetric = TRUE, only.values = TRUE)$values
  set.seed(SEED)
  ap <- parallel(subject = nrow(X), var = ncol(X), rep = 200, cent = 0.05)
  ns <- nScree(x = ev, aparallel = ap$eigen$qevpea)
  comp <- ns$Components
  list(ev = ev, parallel = ap$eigen$qevpea, components = comp, nscree = ns,
       k = as.integer(comp$noc))
}

run_clusters <- function(d, X, coords) {
  log_msg("Raiche non-graphical scree tests")
  rs <- raiche_endmembers(X)
  k <- rs$k
  write.csv(data.frame(rule = c("Optimal coordinates", "Acceleration factor",
                                "Parallel analysis", "Kaiser"),
                       n_components = unlist(rs$components[c("noc", "naf", "nparallel", "nkaiser")])),
            file.path(RES, "05_raiche_endmembers.csv"), row.names = FALSE)
  log_msg("end-members (optimal coordinates): ", k,
          "; AF ", rs$components$naf, ", PA ", rs$components$nparallel, ", Kaiser ", rs$components$nkaiser)

  log_msg("K-means with k = ", k)
  set.seed(SEED)
  km <- kmeans(X, centers = k, nstart = 200, iter.max = 100)
  area <- as.character(d$General_Area)
  ari <- data.frame(pair = "K-means vs sample location", ARI = adjustedRandIndex(km$cluster, area))
  write.csv(ari, file.path(RES, "06_cluster_agreement.csv"), row.names = FALSE)

  # order K-means clusters by their dominant area so colours are stable and readable
  ct <- table(km$cluster, d$General_Area)
  ord <- order(apply(ct, 1, function(r) which.max(r)), -apply(ct, 1, max))
  relab <- setNames(seq_len(k), ord)
  cl <- relab[as.character(km$cluster)]
  ct <- table(Cluster = paste0("C", cl), Area = d$General_Area)
  write.csv(as.data.frame.matrix(ct), file.path(RES, "06_kmeans_by_area.csv"))

  key_set("raiche", rs$components)
  key_set("k_endmembers", k)
  key_set("cluster_agreement", ari)

  coords$KMeans <- factor(paste0("C", cl), levels = paste0("C", seq_len(k)))
  write.csv(coords, file.path(RES, "03_coordinates.csv"), row.names = FALSE)

  # ---- figures ------------------------------------------------------------
  # Raiche scree plot drawn with nFactors' own plotting function, as in the
  # Raiche et al. publication: eigenvalues, parallel analysis, optimal coordinates
  # and acceleration factor on one graph.
  for (t in c("light", "dark")) {
    p <- PAL[[t]]
    out <- if (t == "light") file.path(FIG, "Fig08_raiche_scree.png") else
      file.path(FIG, "dark", "Fig08_raiche_scree.png")
    png(out, width = 7.5, height = 5.5, units = "in", res = 300, bg = p$bg)
    par(bg = p$bg, fg = p$ink2, col.axis = p$ink2, col.lab = p$ink, col.main = p$ink,
        family = "sans", mar = c(4.5, 4.5, 3, 1))
    plotnScree(rs$nscree, main = "Non-graphical solutions to the scree test (Raiche et al.)",
               xlab = "Components", ylab = "Eigenvalues")
    dev.off()
  }

  save_both(function(t) {
    p <- PAL[[t]]
    a <- umap_plot(t, coords, "General_Area", area_colours(t), "Sample location",
                     "Coloured by where the sample was taken") +
      guides(colour = guide_legend(ncol = 1, override.aes = list(size = 3)))
    b <- umap_plot(t, coords, "KMeans", cluster_colours(t, k),
                     sprintf("K-means (k = %d)", k), "Coloured by chemistry alone (K-means)") +
      guides(colour = guide_legend(ncol = 1, override.aes = list(size = 3)))
    a | b
  }, "Fig09_umap_location_vs_kmeans", 13, 5.6)

  save_both(function(t) {
    p <- PAL[[t]]
    m <- as.data.frame(ct); names(m) <- c("Cluster", "Area", "n")
    m$Area <- factor(m$Area, levels = rev(AREAS))
    ggplot(m, aes(Cluster, Area, fill = n)) + geom_tile(colour = p$bg, linewidth = 0.8) +
      geom_text(aes(label = ifelse(n > 0, n, "")), colour = p$ink, size = 3.4) +
      scale_fill_gradient(low = p$bg, high = p$s[1], name = "Samples") +
      labs(x = sprintf("K-means cluster (k = %d)", k), y = NULL,
           title = "Do chemistry clusters match sample locations?") +
      theme_pfas(t) + theme(panel.grid = element_blank())
  }, "Fig10_kmeans_area_table", 7.5, 4.6)

  list(k = k, km = km, cl = cl, coords = coords, raiche = rs)
}
