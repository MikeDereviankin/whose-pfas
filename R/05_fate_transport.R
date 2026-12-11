# Step 7. Fate and transport along the AFFF flow path.
#
# Burn Building -> Downgradient - BB -> Burn Storage -> downgradient canal. The PFAS at
# Burn Storage can only have come from the Burn Building, yet the fingerprint is not
# the same. Short-chain carboxylates sorb least and travel fastest; sulfonates and
# long chains lag; telomer and sulfonamide precursors sorb and transform (to FTCAs,
# PFCAs and PFOS) along the way. Same source, different fingerprint.

family_shares <- function(C) {
  P <- closure(C) * 100
  data.frame(
    `AFFF precursors (FtS + ECF)` = rowSums(P[, c(FAMILIES[["FtS"]], FAMILIES[["ECF precursors"]])]),
    `Short-chain PFCA (C4-C7)`    = rowSums(P[, SHORT_PFCA]),
    `PFOS`                        = P[, "PFOS"],
    `FTCA/FTUCA`                  = rowSums(P[, FAMILIES[["FTCA/FTUCA"]]]),
    check.names = FALSE)
}

run_fate_transport <- function(d, C, coords) {
  log_msg("fate and transport along the flow path")
  src <- d$General_Area == "Burn Building"
  x0 <- mean(d$X_coord[src]); y0 <- mean(d$Y_coord[src])
  dist_bb <- sqrt((d$X_coord - x0)^2 + (d$Y_coord - y0)^2)
  path <- d$General_Area %in% c("Burn Building", "Downgradient - BB", "Burn Storage")
  F <- family_shares(C)
  rho <- sapply(F, function(v) {
    ct <- cor.test(dist_bb[path], v[path], method = "spearman", exact = FALSE)
    c(rho = unname(ct$estimate), p = ct$p.value)
  })
  stations <- aggregate(F[path, ], list(Area = droplevels(d$General_Area[path])), mean)
  stations$distance_units <- tapply(dist_bb[path], droplevels(d$General_Area[path]), mean)
  write.csv(t(rho), file.path(RES, "07_fate_transport_spearman.csv"))
  write.csv(stations, file.path(RES, "07_flow_path_stations.csv"), row.names = FALSE)
  key_set("ft_spearman", as.data.frame(t(rho)))
  key_set("ft_stations", stations)
  log_msg(paste(sprintf("%s rho %.2f", colnames(rho), rho["rho", ]), collapse = "; "))

  # mean fingerprints at the three stations
  P <- closure(C) * 100
  st <- c("Burn Building", "Downgradient - BB", "Burn Storage")
  fp <- do.call(rbind, lapply(st, function(a) {
    s <- d$General_Area == a
    data.frame(Area = a, analyte = ANALYTES, family = FAMILY_OF[ANALYTES],
               pct = colMeans(P[s, , drop = FALSE]))
  }))
  fp$Area <- factor(fp$Area, levels = st,
                    labels = sprintf("%s (%.0f units from the source)", st,
                                     stations$distance_units[match(st, stations$Area)]))
  fp$analyte <- factor(fp$analyte, levels = ANALYTES)

  save_both(function(t) {
    ggplot(fp, aes(analyte, pct, fill = family)) + geom_col(width = 0.8) +
      facet_wrap(~Area, ncol = 1, scales = "free_y") +
      scale_fill_manual(values = family_colours(t), name = NULL) +
      labs(x = NULL, y = "% of summed PFAS",
           title = "Mean fingerprint at three stations on the AFFF flow path") +
      theme_pfas(t) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5),
            legend.position = "top")
  }, "Fig11_flow_path_fingerprints", 11, 7)

  long <- do.call(rbind, lapply(names(F), function(n)
    data.frame(metric = n, distance = dist_bb[path], value = F[[n]][path],
               Area = d$General_Area[path])))
  long$metric <- factor(long$metric, levels = names(F),
                        labels = sprintf("%s  (rho = %.2f)", names(F), rho["rho", ]))
  save_both(function(t) {
    ggplot(long, aes(distance, value, colour = Area)) +
      geom_point(size = 1.6, alpha = 0.85) +
      geom_smooth(aes(group = 1), method = "loess", se = FALSE, colour = PAL[[t]]$ink2,
                  linewidth = 0.7, formula = y ~ x) +
      facet_wrap(~metric, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = area_colours(t), name = NULL) +
      labs(x = "Distance from the Burn Building (site grid units)", y = "% of summed PFAS",
           title = "Family shares against distance from the Burn Building") +
      theme_pfas(t) + theme(legend.position = "bottom")
  }, "Fig12_flow_path_trends", 10, 6.5)

  list(dist_bb = dist_bb, rho = rho, stations = stations)
}
