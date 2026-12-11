# Steps 11-12. Mixtures located on the UMAP, and the Vacant Land question.

position_share <- function(Y, from, to, s) {
  # fraction of the way from centroid 'from' (0) to centroid 'to' (1) for rows s,
  # by projection onto the line between the two centroids
  a <- colMeans(Y[from, , drop = FALSE]); b <- colMeans(Y[to, , drop = FALSE])
  u <- b - a
  f <- as.numeric(sweep(Y[s, , drop = FALSE], 2, a) %*% u) / sum(u^2)
  pmin(pmax(f, 0), 1)
}

run_mixtures_vacant <- function(d, C, coords, cn, cl, sq) {
  log_msg("downgradient canal: estimated site share (no measured fractions available)")
  held <- cn$held
  canal <- d$General_Area == "Canal - Downgradient"
  up <- d$General_Area == "Canal - Upgradient"
  bs <- d$General_Area == "Burn Storage"
  U3 <- as.matrix(coords[, c("PresV1", "PresV2", "PresV3")])
  hcanal <- held$General_Area == "Canal - Downgradient"
  stopifnot(identical(held$Sample_ID[hcanal], d$Sample_ID[canal]))
  est <- data.frame(
    `UMAP position` = position_share(U3, up, bs, canal),
    `PFOS balance` = 1 - sq$up_est,
    held[hcanal, grep("^expert: ", names(held))], check.names = FALSE)
  names(est) <- sub("^expert: ", "", names(est))
  mix <- data.frame(method = names(est),
                    median_site_share = sapply(est, median),
                    frac_below_005_or_above_095 = sapply(est, function(v) mean(v < 0.05 | v > 0.95)),
                    rho_with_pfos_balance = sapply(est, function(v) cor(v, est[["PFOS balance"]], method = "spearman")),
                    row.names = NULL)
  write.csv(mix, file.path(RES, "11_canal_mixture_scores.csv"), row.names = FALSE)
  write.csv(cbind(Sample_ID = d$Sample_ID[canal], est),
            file.path(RES, "11_canal_mixture_estimates.csv"), row.names = FALSE)
  key_set("canal_mixture_scores", mix)

  # ---- Vacant Land ----------------------------------------------------------
  log_msg("Vacant Land")
  vl <- d$General_Area == "Vacant Land"
  # 1) detected AFFF markers in the raw lab data (no imputation)
  raw <- as.matrix(d[ANALYTES])
  marker_share <- rowSums(raw[, AFFF_MARKERS]) / rowSums(raw) * 100
  n_marker <- rowSums(raw[, AFFF_MARKERS] > 0)
  # 2) who are its neighbours on the UMAP and in the full 43-analyte space?
  ref <- !vl & !canal
  nnU <- get.knnx(U3[ref, ], U3[vl, ], k = 15)$nn.index
  nnX <- get.knnx(TRANSFORMS[["Centred log-ratio"]](C)[ref, ],
                  TRANSFORMS[["Centred log-ratio"]](C)[vl, ], k = 15)$nn.index
  ref_area <- as.character(d$General_Area[ref])
  nb <- function(nn) table(factor(ref_area[nn], levels = AREAS[AREAS %in% unique(ref_area)])) / length(nn)
  # 3) CNN verdicts
  hv <- held$General_Area == "Vacant Land"
  pcols <- grep("^(expert|naive): ", names(held), value = TRUE)
  verdict <- data.frame(model = pcols,
                        median_p_afff = sapply(pcols, function(p) median(held[hv, p])),
                        n_called_afff = sapply(pcols, function(p) sum(held[hv, p] > 0.5)),
                        n = sum(hv), row.names = NULL)
  write.csv(verdict, file.path(RES, "12_vacant_land_cnn_verdict.csv"), row.names = FALSE)
  vl_summary <- list(
    n = sum(vl),
    kmeans_cluster = table(coords$KMeans[vl]),
    cluster_partners = table(droplevels(d$General_Area[coords$KMeans == names(which.max(table(coords$KMeans[vl])))])),
    umap_neighbours = round(nb(nnU), 3), clr_neighbours = round(nb(nnX), 3),
    n_with_any_afff_marker = sum(n_marker[vl] > 0),
    marker_share_median = median(marker_share[vl]), marker_share_max = max(marker_share[vl]),
    marker_share_burn_building_median = median(marker_share[d$General_Area == "Burn Building"]),
    marker_share_upgradient_bb_median = median(marker_share[d$General_Area == "Upgradient - BB"]))
  key_set("vacant_land", vl_summary)
  key_set("vacant_land_cnn", verdict)
  saveRDS(vl_summary, file.path(RES, "12_vacant_land_summary.rds"))
  log_msg(sprintf("Vacant Land: %d of %d samples carry any detected AFFF marker (median share %.2f%%)",
                  vl_summary$n_with_any_afff_marker, vl_summary$n, vl_summary$marker_share_median))

  # ---- figures ------------------------------------------------------------
  show <- c("UMAP position", names(CNN_VARIANTS))
  long <- do.call(rbind, lapply(show, function(n)
    data.frame(method = n, pfos = est[["PFOS balance"]], est = est[[n]])))
  lab <- mix[match(show, mix$method), ]
  long$method <- factor(long$method, levels = show,
                        labels = sprintf("%s\nrho = %.2f; %.0f%% below 0.05 or above 0.95", show,
                                         lab$rho_with_pfos_balance, 100 * lab$frac_below_005_or_above_095))
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(long, aes(pfos, est)) +
      geom_abline(slope = 1, intercept = 0, colour = p$muted, linetype = "dashed") +
      geom_point(colour = p$s[1], size = 1.8, alpha = 0.85) +
      facet_wrap(~method, nrow = 1) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      labs(x = "Site (AFFF) share from the PFOS two end-member balance",
           y = "Site (AFFF) share or P(AFFF)",
           title = "Downgradient canal: two independent estimates of the site share, and the CNN probabilities") +
      theme_pfas(t)
  }, "Fig14_canal_mixtures", 14, 4.4)

  vlong <- do.call(rbind, lapply(pcols, function(pc)
    data.frame(model = pc, p = held[hv, pc])))
  vlong$scheme <- ifelse(grepl("^expert", vlong$model), "Expert labels (fate and transport known)",
                         "Naive labels (Burn Building = AFFF)")
  vlong$model <- sub("^(expert|naive): ", "", vlong$model)
  vlong$model <- factor(vlong$model, levels = rev(cn$models))
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(vlong, aes(p, model)) +
      geom_vline(xintercept = 0.5, colour = p$muted, linetype = "dashed") +
      geom_jitter(height = 0.18, width = 0, size = 1.4, alpha = 0.8, colour = p$s[6]) +
      facet_wrap(~scheme, ncol = 2) + scale_x_continuous(limits = c(0, 1)) +
      labs(x = "Predicted probability that a Vacant Land sample is AFFF-impacted (49 samples)",
           y = NULL, title = "CNN probability of AFFF impact, Vacant Land samples") +
      theme_pfas(t)
  }, "Fig15_vacant_land_cnn", 12, 4)

  list(mix = mix, est = est, verdict = verdict, vl = vl_summary)
}
