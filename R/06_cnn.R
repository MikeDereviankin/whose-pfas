# Steps 8-10. CNN: AFFF-impacted or not? Then the mixtures, then the Vacant Land.
#
# Labels come from the conceptual site model, not from the chemistry:
#   AFFF-impacted : Burn Building, Downgradient - BB, Burn Storage
#   not impacted  : Canal - Upgradient, Upgradient Industry, Retention Pond, Upgradient - BB
# Every sample from a labelled area is used, as it would be for field samples; nothing
# is known about which samples are mixtures. The downgradient canal and the Vacant Land
# are held out.
#
# Two labelling schemes are compared:
#   expert : the CSM labels above (fate and transport built in: Burn Storage is AFFF)
#   naive  : AFFF = the Burn Building point source only, as a black box would learn it
#            if nobody told it that the plume changes as it moves

CNN_VARIANTS <- list(
  "CNN-A (8 filters, width 3)"           = list(convs = list(c(8, 3)),  hidden = 16),
  "CNN-B (16 filters, width 5)"          = list(convs = list(c(16, 5)), hidden = 32),
  "CNN-C (two layers, 16 + 16, width 3)" = list(convs = list(c(16, 3), c(16, 3)), hidden = 32)
)

standardize <- function(Xtr, Xte) {
  mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
  list(tr = sweep(sweep(Xtr, 2, mu), 2, s, "/"), te = sweep(sweep(Xte, 2, mu), 2, s, "/"))
}

fit_predict <- function(model, Xtr, ytr, Xte, seeds = 1:2) {
  z <- standardize(Xtr, Xte)
  v <- CNN_VARIANTS[[model]]
  rowMeans(sapply(seeds, function(s) {
    net <- cnn_fit(z$tr, ytr, convs = v$convs, hidden = v$hidden, seed = s)
    cnn_predict(net, z$te)[, "AFFF"]
  }))
}

stratified_folds <- function(y, k, seed) {
  set.seed(seed); f <- integer(length(y))
  for (lv in unique(y)) { i <- which(y == lv); f[i] <- sample(rep_len(seq_len(k), length(i))) }
  f
}

run_cnn <- function(d, X, coords, reps = 2) {
  models <- names(CNN_VARIANTS)
  pure <- rep(TRUE, nrow(d))
  tr_expert <- pure & d$General_Area %in% c(AFFF_AREAS, NOT_AFFF_AREAS)
  y_expert <- ifelse(d$General_Area[tr_expert] %in% AFFF_AREAS, "AFFF", "Not AFFF")

  # ---- cross-validated performance (expert labels) -------------------------
  log_msg("CNN cross-validation, expert labels")
  Xe <- X[tr_expert, ]; areas_e <- droplevels(d$General_Area[tr_expert])
  cv_rows <- list(); oof <- matrix(NA, sum(tr_expert), length(models), dimnames = list(NULL, models))
  for (r in seq_len(reps)) {
    folds <- stratified_folds(paste(y_expert, areas_e), 5, SEED + r)
    for (m in models) {
      p <- numeric(length(y_expert))
      for (k in 1:5) {
        te <- folds == k
        p[te] <- fit_predict(m, Xe[!te, ], y_expert[!te], Xe[te, , drop = FALSE], seeds = 1)
      }
      if (r == 1) oof[, m] <- p
      pred <- ifelse(p > 0.5, "AFFF", "Not AFFF")
      bal <- mean(c(mean(pred[y_expert == "AFFF"] == "AFFF"),
                    mean(pred[y_expert == "Not AFFF"] == "Not AFFF")))
      cv_rows[[length(cv_rows) + 1]] <- data.frame(model = m, repeat_ = r, balanced_accuracy = bal)
    }
    log_msg("  repeat ", r, " done")
  }
  cv <- do.call(rbind, cv_rows)
  cv_sum <- aggregate(balanced_accuracy ~ model, cv, function(v) c(mean = mean(v), min = min(v), max = max(v)))
  cv_sum <- data.frame(model = cv_sum$model, cv_sum$balanced_accuracy)
  write.csv(cv_sum, file.path(RES, "08_cnn_cv_expert.csv"), row.names = FALSE)
  by_area <- aggregate(oof, list(Area = areas_e), function(p) mean(p > 0.5))
  write.csv(by_area, file.path(RES, "08_cnn_oof_called_afff_by_area.csv"), row.names = FALSE)
  key_set("cnn_cv_expert", cv_sum)

  # ---- the fate-and-transport test: naive point-source labels --------------
  log_msg("naive labels: Burn Building as the only AFFF")
  tr_naive <- pure & d$General_Area %in% c("Burn Building", NOT_AFFF_AREAS)
  y_naive <- ifelse(d$General_Area[tr_naive] == "Burn Building", "AFFF", "Not AFFF")
  flow <- pure & d$General_Area %in% c("Downgradient - BB", "Burn Storage")
  naive_flow <- sapply(models, function(m) fit_predict(m, X[tr_naive, ], y_naive, X[flow, , drop = FALSE]))
  naive_tab <- aggregate(naive_flow, list(Area = droplevels(d$General_Area[flow])),
                         function(p) mean(p > 0.5))
  write.csv(naive_tab, file.path(RES, "09_naive_labels_flow_path_called_afff.csv"), row.names = FALSE)
  key_set("naive_flow", naive_tab)

  # ---- final expert models on all training samples -------------------------
  log_msg("final models on all labelled samples; predicting held-out samples")
  hold <- !tr_expert
  P_hold <- sapply(models, function(m) fit_predict(m, X[tr_expert, ], y_expert, X[hold, , drop = FALSE]))
  P_naive_hold <- sapply(models, function(m) fit_predict(m, X[tr_naive, ], y_naive, X[hold, , drop = FALSE]))
  held <- data.frame(Sample_ID = d$Sample_ID[hold], General_Area = d$General_Area[hold],
                     setNames(as.data.frame(P_hold), paste0("expert: ", models)),
                     setNames(as.data.frame(P_naive_hold), paste0("naive: ", models)),
                     check.names = FALSE)
  write.csv(held, file.path(RES, "10_heldout_p_afff.csv"), row.names = FALSE)

  grp <- as.character(held$General_Area)
  grp_tab <- aggregate(held[, grep("^(expert|naive): ", names(held))], list(Group = trimws(grp)),
                       function(p) mean(p > 0.5))
  write.csv(grp_tab, file.path(RES, "10_heldout_called_afff_by_group.csv"), row.names = FALSE)
  key_set("heldout_called_afff", grp_tab)

  # ---- figures ------------------------------------------------------------
  exp_flow <- by_area[by_area$Area %in% c("Downgradient - BB", "Burn Storage"), ]
  canal_rows <- grp == "Canal - Downgradient"
  fig <- rbind(
    do.call(rbind, lapply(models, function(m) data.frame(
      model = m, scheme = "Expert labels", group = c("Downgradient - BB", "Burn Storage"),
      called = exp_flow[[m]][match(c("Downgradient - BB", "Burn Storage"), exp_flow$Area)]))),
    do.call(rbind, lapply(models, function(m) data.frame(
      model = m, scheme = "Naive labels", group = c("Downgradient - BB", "Burn Storage"),
      called = naive_tab[[m]][match(c("Downgradient - BB", "Burn Storage"), naive_tab$Area)]))),
    do.call(rbind, lapply(models, function(m) data.frame(
      model = m, scheme = c("Expert labels", "Naive labels"), group = "Downgradient canal",
      called = c(mean(held[canal_rows, paste0("expert: ", m)] > 0.5),
                 mean(held[canal_rows, paste0("naive: ", m)] > 0.5))))))
  fig$group <- factor(fig$group, levels = c("Downgradient - BB", "Burn Storage",
                                            "Downgradient canal"))
  fig$model <- factor(fig$model, levels = rev(models))
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(fig, aes(called * 100, model, fill = scheme)) +
      geom_col(position = position_dodge(width = 0.75), width = 0.7) +
      geom_text(aes(label = sprintf("%.0f%%", called * 100)), position = position_dodge(width = 0.75),
                hjust = -0.15, size = 2.9, colour = p$ink2) +
      facet_wrap(~group, nrow = 1) +
      scale_fill_manual(values = c("Expert labels" = p$s[3], "Naive labels" = p$s[2]), name = NULL) +
      scale_x_continuous(limits = c(0, 118), breaks = c(0, 50, 100)) +
      labs(x = "Samples called AFFF-impacted (%)", y = NULL,
           title = "AFFF calls under transport-aware (expert) and point-source (naive) labels") +
      theme_pfas(t) + theme(legend.position = "top")
  }, "Fig13_naive_vs_expert_labels", 13, 4.4)

  p_all <- rep(NA_real_, nrow(d))
  p_all[tr_expert] <- oof[, names(CNN_VARIANTS)[3]]
  p_all[hold] <- P_hold[, names(CNN_VARIANTS)[3]]
  cc <- coords; cc$p_afff <- p_all
  save_both(function(t) {
    p <- PAL[[t]]
    cc$vl <- ifelse(cc$General_Area == "Vacant Land", "Vacant Land", "Other areas")
    g <- umap_plot(t, cc, "p_afff",
                     scale_colour_gradient2(low = p$s[1], mid = p$neutral, high = p$s[8],
                                            midpoint = 0.5, limits = c(0, 1)),
                     "CNN-C\nP(AFFF)",
                     "CNN-C probability of AFFF impact on the site UMAP",
                     continuous = TRUE)
    v <- cc$General_Area == "Vacant Land"
    g + geom_point(data = cc[v, ], aes(PresV3, PresV2), shape = 21, size = 2.9, stroke = 0.45,
                   colour = p$ink, fill = NA, inherit.aes = FALSE) +
      annotate("text", x = max(cc$PresV3[v]), y = max(cc$PresV2[v]) + 0.4,
               label = "Vacant Land (ringed)", hjust = 1,
                 colour = p$ink, size = 3.6, fontface = "bold")
  }, "Fig16_umap_cnn_probability", 9.5, 6.5)

  list(cv = cv, cv_sum = cv_sum, oof = oof, by_area = by_area, naive_tab = naive_tab,
       held = held, models = models, tr_expert = tr_expert, y_expert = y_expert)
}
