# Step 1. Non-detects: multiple imputation by chained equations (MICE).
#
# A zero in the lab file is a non-detect, not a true zero. The lab file carries no
# detection limits, so assumed method detection limits (MDL) are read from
# data/assumed_detection_limits.csv: a method-typical MDL for each analyte, lowered
# to the lowest detect where needed so that no detect sits below its MDL.
# Non-detects are set to NA and imputed on the log10 scale with Bayesian linear
# regression ("norm"). Predictors are the analytes that correlate with each target
# plus three site covariates that should govern PFAS concentrations:
#   * log10 distance from the Burn Building (the AFFF point source);
#   * position along the groundwater flow path (projection on the Burn Building ->
#     downgradient canal direction), which separates upgradient from downgradient;
#   * log10 of the summed detected PFAS in the sample (overall load).
# A regression fitted to detects predicts values above the MDL, so the draws for
# each analyte are rescaled, keeping their rank order, into [MDL / 10, MDL]: MICE
# decides which non-detects are likely higher or lower, the censoring interval
# decides how high they can be. Five imputations are averaged on the log scale.

DL_FILE <- file.path(ROOT, "data", "assumed_detection_limits.csv")

site_covariates <- function(d) {
  cen <- function(a) colMeans(d[d$General_Area == a, c("X_coord", "Y_coord")])
  bb <- cen("Burn Building"); cd <- cen("Canal - Downgradient")
  u <- (cd - bb) / sqrt(sum((cd - bb)^2))
  xy <- as.matrix(d[, c("X_coord", "Y_coord")])
  data.frame(cov_log_dist_bb = log10(sqrt(rowSums(sweep(xy, 2, bb)^2)) + 1),
             cov_flow_position = as.vector(sweep(xy, 2, bb) %*% u),
             cov_log_detected_load = log10(rowSums(d[ANALYTES])))
}

impute_nondetects <- function(d, m = 5, maxit = 20) {
  X <- as.matrix(d[ANALYTES])
  nd <- X == 0
  dl <- read.csv(DL_FILE, check.names = FALSE)
  mdl <- setNames(dl$MDL, dl$analyte)[ANALYTES]
  stopifnot(!anyNA(mdl), all(apply(X, 2, function(v) min(v[v > 0])) >= mdl - 1e-9))
  L <- log10(X)
  L[nd] <- NA
  colnames(L) <- make.names(ANALYTES)
  cv <- site_covariates(d)
  D <- cbind(as.data.frame(L), cv)

  pred <- quickpred(D, mincor = 0.3, minpuc = 0.25)
  pred[make.names(ANALYTES), names(cv)] <- 1          # covariates inform every analyte
  pred[names(cv), ] <- 0
  meth <- setNames(c(rep("norm", length(ANALYTES)), rep("", ncol(cv))), names(D))
  meth[make.names(ANALYTES)][!colSums(nd)] <- ""
  post <- setNames(rep("", ncol(D)), names(D))
  for (j in seq_along(ANALYTES)) {
    lo <- log10(mdl[j] / 10); hi <- log10(mdl[j])
    post[make.names(ANALYTES)[j]] <- sprintf(paste0("v <- imp[[j]][, i]; ",
                              "imp[[j]][, i] <- %f + (%f - %f) * rank(v) / (length(v) + 1)"),
                       lo, hi, lo)
  }
  imp <- mice(D, m = m, maxit = maxit, method = meth,
              predictorMatrix = pred, post = post, seed = SEED, printFlag = FALSE)
  stack <- simplify2array(lapply(seq_len(m), function(i)
    as.matrix(complete(imp, i)[, make.names(ANALYTES)])))
  Lbar <- apply(stack, c(1, 2), mean)
  between_sd <- apply(stack, c(1, 2), sd)[nd]

  out <- 10^Lbar
  colnames(out) <- ANALYTES
  # how strongly each covariate relates to detected log concentrations (median |rho|)
  cov_rho <- sapply(cv, function(z) median(abs(sapply(seq_along(ANALYTES), function(j) {
    ok <- !nd[, j]; if (sum(ok) < 10) NA else suppressWarnings(cor(z[ok], L[ok, j], method = "spearman"))
  })), na.rm = TRUE))
  list(conc = out, nd = nd, rl = mdl, imp = imp, covariate_rho = cov_rho,
       summary = data.frame(analyte = ANALYTES,
                            nd_fraction = colMeans(nd),
                            assumed_MDL = unname(mdl),
                            median_imputed = sapply(seq_along(ANALYTES), function(j)
                              if (any(nd[, j])) median(out[nd[, j], j]) else NA)),
       between_imputation_sd_log10 = median(between_sd))
}

run_impute <- function(d) {
  log_msg("imputing non-detects with MICE")
  r <- impute_nondetects(d)
  write.csv(r$summary, file.path(RES, "01_nondetect_summary.csv"), row.names = FALSE)
  key_set("nd_fraction_overall", mean(r$nd))
  key_set("nd_between_imputation_sd_log10", r$between_imputation_sd_log10)
  key_set("mice_covariate_median_abs_rho", as.list(round(r$covariate_rho, 3)))
  imputed_share <- rowSums(r$conc * r$nd) / rowSums(r$conc)
  key_set("imputed_share_of_total_median", median(imputed_share))
  key_set("imputed_share_of_total_max", max(imputed_share))
  log_msg(sprintf("non-detects %.1f%%; imputed values are a median %.3f%% of each sample's total",
                  100 * mean(r$nd), 100 * median(imputed_share)))
  r
}

fig_example_fingerprints <- function(d, C) {
  # one representative well per area: the sample closest to its area's median profile
  P <- closure(C) * 100
  areas <- c("Burn Building", "Burn Storage", "Canal - Upgradient", "Upgradient Industry",
             "Retention Pond", "Vacant Land")
  rows <- do.call(rbind, lapply(areas, function(a) {
    s <- which(d$General_Area == a)
    med <- apply(P[s, ], 2, median)
    i <- s[which.min(rowSums(sweep(P[s, ], 2, med)^2))]
    data.frame(Area = sprintf("%s (%s)", a, d$Sample_ID[i]), analyte = ANALYTES,
               family = FAMILY_OF[ANALYTES], pct = P[i, ])
  }))
  rows$analyte <- factor(rows$analyte, levels = ANALYTES)
  rows$Area <- factor(rows$Area, levels = unique(rows$Area))
  rows$family <- factor(rows$family, levels = names(FAMILIES))
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(rows, aes(analyte, pct, fill = family)) + geom_col(width = 0.75) +
      facet_wrap(~Area, ncol = 2, scales = "free_y") +
      scale_fill_manual(values = family_colours(t), name = NULL, breaks = names(FAMILIES)) +
      scale_y_continuous(labels = function(v) paste0(v, "%"), expand = expansion(mult = c(0, 0.06))) +
      labs(x = NULL, y = "Share of summed PFAS (%)",
           title = "Representative fingerprint for six sampling areas") +
      theme_pfas(t, base = 12) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5, colour = p$ink),
            axis.text.y = element_text(size = 9, colour = p$ink),
            panel.grid.major.x = element_blank(),
            panel.border = element_rect(colour = p$axis, fill = NA, linewidth = 0.4),
            panel.spacing = unit(0.8, "lines"),
            strip.text = element_text(hjust = 0, size = 11),
            legend.position = "top")
  }, "Fig02_example_fingerprints", 12, 8)
}
