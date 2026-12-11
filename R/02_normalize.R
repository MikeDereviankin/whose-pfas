# Step 2. Normalization: which transform makes the analytes closest to normal?
#
# Each candidate is applied to the imputed concentrations, then every analyte is
# tested with Shapiro-Wilk. Data from several sources are multimodal by nature, so
# no transform will pass for every analyte; the test is used to rank transforms,
# not to certify normality.

TRANSFORMS <- list(
  "Raw concentration"     = function(C) C,
  "log10 concentration"   = function(C) log10(C),
  "Percent of total"      = function(C) closure(C) * 100,
  "Square-root percent"   = function(C) sqrt(closure(C) * 100),
  "Arcsine square root"   = function(C) asin(sqrt(closure(C))),
  "log10 percent"         = function(C) log10(closure(C) * 100),
  "Centred log-ratio"     = function(C) { L <- log(closure(C)); L - rowMeans(L) }
)

shapiro_table <- function(C) {
  do.call(rbind, lapply(names(TRANSFORMS), function(nm) {
    X <- TRANSFORMS[[nm]](C)
    sw <- apply(X, 2, function(v) shapiro.test(v))
    W <- sapply(sw, `[[`, "statistic"); p <- sapply(sw, `[[`, "p.value")
    data.frame(transform = nm, analyte = ANALYTES, W = unname(W), p = unname(p))
  }))
}

run_normalize <- function(C) {
  log_msg("comparing normalization transforms with Shapiro-Wilk")
  sw <- shapiro_table(C)
  summ <- do.call(rbind, lapply(split(sw, sw$transform), function(s)
    data.frame(transform = s$transform[1], median_W = median(s$W), mean_W = mean(s$W),
               n_pass_005 = sum(s$p > 0.05), n_analytes = nrow(s))))
  summ <- summ[order(-summ$median_W), ]
  write.csv(sw, file.path(RES, "02_shapiro_by_analyte.csv"), row.names = FALSE)
  write.csv(summ, file.path(RES, "02_shapiro_summary.csv"), row.names = FALSE)
  best <- summ$transform[1]
  key_set("normalization_best", best)
  key_set("normalization_summary", summ)
  log_msg("most normal: ", best, sprintf(" (median W %.3f)", summ$median_W[1]))

  sw$transform <- factor(sw$transform, levels = rev(summ$transform))
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(sw, aes(W, transform)) +
      geom_boxplot(outlier.shape = NA, fill = p$bg, colour = p$ink2, width = 0.6) +
      geom_jitter(aes(colour = transform == best), height = 0.15, size = 0.9, alpha = 0.7,
                  show.legend = FALSE) +
      scale_colour_manual(values = c(`FALSE` = p$neutral, `TRUE` = p$s[1])) +
      labs(x = "Shapiro-Wilk W (one point per analyte; 1 = perfectly normal)", y = NULL,
           title = "Which transform makes the 43 analytes most normal?") +
      theme_pfas(t)
  }, "Fig03_normalization_shapiro", 8, 4.2)

  list(best = best, X = TRANSFORMS[[best]](C), summary = summ)
}
