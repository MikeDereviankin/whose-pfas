# Step 8. Site context, study design and the questions the reviewers raised:
#   * what PFAS are (the 43 analytes by family and chain length);
#   * the conceptual site model on the site grid, with flow direction;
#   * the study design as a flow diagram (no results);
#   * K-means clusters on the site map, to check chemistry clusters against location;
#   * how the fingerprint changes with distance from the point source;
#   * the upgradient (industrial) contribution to the downgradient canal;
#   * whether the Vacant Land could be reached by the AFFF plume.

CARBONS <- c(PFBA = 4, PFPeA = 5, PFHxA = 6, PFHpA = 7, PFOA = 8, PFNA = 9, PFDA = 10,
             PFUnDA = 11, PFDoDA = 12, PFTrDA = 13, PFTeDA = 14,
             PFBS = 4, PFPeS = 5, PFHxS = 6, PFHpS = 7, PFOS = 8, PFNS = 9, PFDS = 10,
             `4:2 FtS` = 6, `6:2 FtS` = 8, `8:2 FtS` = 10, `10:2 FtS` = 12,
             FOSA = 8, `N-MeFOSA` = 8, `N-EtFOSA` = 8, `N-MeFOSE` = 8, `N-EtFOSE` = 8,
             MeFOSAA = 8, EtFOSAA = 8,
             `4:2 FTCA` = 6, `6:2 FTCA` = 8, `8:2 FTCA` = 10, `6:2 FTUCA` = 8, `8:2 FTUCA` = 10,
             `10:2 FTUCA` = 12,
             `HFPO-DA` = 6, PFMPA = 4, PFMBA = 5, DONA = 7, `9Cl-PF3ONS` = 8,
             `11Cl-PF3OUdS` = 10, PFECHS = 8, ADONA = 7)

area_centroids <- function(d) {
  cen <- aggregate(cbind(X_coord, Y_coord) ~ General_Area, d, mean)
  cen$General_Area <- as.character(cen$General_Area)
  cen
}

# ---- what PFAS are ----------------------------------------------------------
fig_pfas_primer <- function() {
  # skeletal (zigzag) structures: each vertex is a carbon; F atoms drawn on the
  # fluorinated carbons, H-bearing carbons left plain, head group at the right end
  mol <- function(name, nF, nH, head, y0) {
    n <- nF + nH
    x <- seq_len(n) * 0.9; y <- y0 + ifelse(seq_len(n) %% 2 == 1, 0, 0.32)
    list(atoms = data.frame(mol = name, x = x, y = y, fl = seq_len(n) <= nF,
                            up = seq_len(n) %% 2 == 0),
         head = data.frame(mol = name, x = max(x) + 0.95, y = y[n] + ifelse(n %% 2 == 0, -0.16, 0.16),
                           xb = max(x), yb = y[n], label = head),
         title = data.frame(mol = name, x = 0.55, y = y0 + 1.2, label = name))
  }
  M <- list(mol("PFOA  perfluorooctanoic acid (C8)", 7, 0, "COOH", 7.8),
            mol("PFOS  perfluorooctane sulfonic acid (C8)", 8, 0, "SO3H", 5.4),
            mol("6:2 FtS  fluorotelomer sulfonate, AFFF precursor (C8)", 6, 2, "SO3H", 3.0),
            mol("PFBA  perfluorobutanoic acid, short chain (C4)", 3, 0, "COOH", 0.6))
  atoms <- do.call(rbind, lapply(M, `[[`, "atoms"))
  heads <- do.call(rbind, lapply(M, `[[`, "head"))
  titles <- do.call(rbind, lapply(M, `[[`, "title"))
  fl <- atoms[atoms$fl, ]
  fF <- rbind(transform(fl, fx = x - 0.2, fy = y + ifelse(up, 0.42, -0.42)),
              transform(fl, fx = x + 0.2, fy = y + ifelse(up, 0.42, -0.42)))
  tiles <- data.frame(analyte = ANALYTES, family = FAMILY_OF[ANALYTES], carbons = CARBONS[ANALYTES])
  tiles <- tiles[order(tiles$family, tiles$carbons), ]
  tiles$slot <- ave(tiles$carbons, tiles$family, tiles$carbons, FUN = seq_along)
  save_both(function(t) {
    p <- PAL[[t]]
    cF <- unname(FAMILY_COLS[[t]]["PFCA"]); cH <- p$neutral; cHead <- unname(FAMILY_COLS[[t]]["FtS"])
    a <- ggplot() +
      geom_segment(data = fF, aes(x, y, xend = fx, yend = fy), colour = cF, linewidth = 0.5) +
      geom_text(data = fF, aes(fx, fy + ifelse(up, 0.1, -0.1), label = "F"), colour = cF,
                size = 3, fontface = "bold") +
      geom_path(data = atoms, aes(x, y, group = mol), colour = p$ink2, linewidth = 1.1, lineend = "round") +
      geom_segment(data = heads, aes(xb, yb, xend = x - 0.38, yend = y), colour = p$ink2, linewidth = 1.1) +
      geom_point(data = atoms, aes(x, y, fill = fl), shape = 21, size = 4.2, colour = p$bg, stroke = 0.7) +
      geom_label(data = heads, aes(x, y, label = label), size = 3.3, fill = cHead, colour = "white",
                 fontface = "bold", label.size = 0, label.r = unit(0.15, "lines")) +
      geom_text(data = titles, aes(x, y, label = mol), hjust = 0, size = 3.4, colour = p$ink, fontface = "bold") +
      scale_fill_manual(values = c(`TRUE` = cF, `FALSE` = cH), labels = c(`TRUE` = "CF2 / CF3 carbon",
                        `FALSE` = "CH2 carbon (site of transformation)"), name = NULL, breaks = c("TRUE", "FALSE")) +
      annotate("label", x = 11.9, y = 7.0, hjust = 0.5, size = 3, colour = p$ink2, fill = p$bg, label.size = 0.2,
               label = "Fluorinated tail:\nhydrophobic, resistant\nto degradation") +
      annotate("label", x = 11.9, y = 3.0, hjust = 0.5, size = 3, colour = p$ink2, fill = p$bg, label.size = 0.2,
               label = "Polar head group:\nCOOH (PFCA) or\nSO3H (PFSA, FtS)") +
      coord_equal(xlim = c(0.3, 13.8), ylim = c(-0.1, 9.3), expand = FALSE) +
      labs(title = "A  PFAS structure: fluorinated carbon chain and polar head group", x = NULL, y = NULL) +
      theme_pfas(t) + theme(axis.text = element_blank(), panel.grid.major = element_blank(),
                            axis.line = element_blank(), legend.position = "bottom")
    # analytes sharing a family and a carbon count are stacked as separate rows
    tiles2 <- tiles
    tiles2$row <- paste(tiles2$family, tiles2$slot)
    tiles2$row <- factor(tiles2$row, levels = rev(unique(tiles2$row[order(match(tiles2$family, names(FAMILIES)), tiles2$slot)])))
    p <- PAL[[t]]
    b <- ggplot(tiles2, aes(carbons, row)) +
      geom_tile(aes(fill = family), width = 0.94, height = 0.86, colour = p$bg, linewidth = 0.4) +
      geom_text(aes(label = analyte, colour = family %in% c("PFSA")), size = 2.3, fontface = "bold",
                show.legend = FALSE) +
      scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#1b1b1b"), guide = "none") +
      scale_fill_manual(values = family_colours(t), name = NULL, breaks = names(FAMILIES)) +
      scale_x_continuous(breaks = 4:14) +
      labs(title = "B  The 43 analytes measured, by family and number of carbons",
           x = "Carbons in the molecule", y = NULL) +
      theme_pfas(t) + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
                            legend.position = "bottom")
    a / b + plot_layout(heights = c(1.25, 1.15))
  }, "Fig01b_pfas_primer", 10, 10)
}

# ---- conceptual site model --------------------------------------------------
fig_site_map <- function(d) {
  # Layered conceptual site model: area footprints (convex hulls), the canal corridor,
  # groundwater and canal flow, the AFFF point source and the area under investigation.
  hull <- do.call(rbind, lapply(split(d, d$General_Area), function(g) {
    if (nrow(g) < 3) return(NULL)
    xy <- as.matrix(g[, c("X_coord", "Y_coord")])
    med <- apply(xy, 2, median)
    dd <- sqrt(rowSums(sweep(xy, 2, med)^2))
    xy <- xy[dd <= quantile(dd, 0.8), , drop = FALSE]                 # core footprint: 80% nearest the centre
    cx <- colMeans(xy); xy <- sweep(sweep(xy, 2, cx) * 1.15, 2, cx, "+")  # pad slightly
    h <- chull(xy); data.frame(General_Area = g$General_Area[1], x = xy[h, 1], y = xy[h, 2])
  }))
  hull$General_Area <- factor(hull$General_Area, levels = AREAS)
  cen <- area_centroids(d)
  get <- function(a) unlist(cen[cen$General_Area == a, 2:3])
  bb <- get("Burn Building"); dg <- get("Downgradient - BB"); bs <- get("Burn Storage")
  cd <- get("Canal - Downgradient")
  canal <- grepl("^Canal", d$General_Area)
  cx <- mean(d$X_coord[canal])
  path <- data.frame(x = c(bb[1], dg[1], bs[1], cd[1] - 5), y = c(bb[2] - 2, dg[2], bs[2], cd[2] + 6))
  save_both(function(t) {
    p <- PAL[[t]]; ac <- AREA_COLS[[t]]
    canal_fill <- if (t == "light") "#BFE3F0" else "#1E4A5C"
    ggplot() +
      # layer 1: canal corridor
      annotate("rect", xmin = cx - 5, xmax = cx + 5, ymin = 0, ymax = 100, fill = canal_fill, alpha = 0.8) +
      annotate("segment", x = cx, xend = cx, y = 97, yend = 4, colour = p$ink2, linewidth = 0.5,
               arrow = arrow(length = unit(0.22, "cm"), type = "closed")) +
      annotate("text", x = cx + 0.8, y = 99, label = "Canal (flows south)", size = 2.8, colour = p$ink2,
               hjust = 0.5, fontface = "italic") +
      # layer 2: area footprints
      geom_polygon(data = hull, aes(x, y, fill = General_Area, colour = General_Area),
                   alpha = 0.28, linewidth = 0.6) +
      # layer 3: samples (faint)
      geom_point(data = d, aes(X_coord, Y_coord, colour = General_Area), size = 0.7, alpha = 0.55, stroke = 0) +
      # layer 4: regional flow and the AFFF flow path
      annotate("segment", x = 6, xend = 30, y = 60, yend = 42, colour = p$ink2, linewidth = 0.6,
               linetype = "dashed", arrow = arrow(length = unit(0.22, "cm"), type = "closed")) +
      annotate("text", x = 4, y = 66, label = "Regional groundwater flow\n(upgradient to downgradient)",
               size = 2.7, colour = p$ink2, hjust = 0, lineheight = 0.9) +
      geom_path(data = path, aes(x, y), colour = ac[["Burn Building"]], linewidth = 2.2, alpha = 0.75,
                lineend = "round", arrow = arrow(length = unit(0.35, "cm"), type = "closed")) +
      annotate("label", x = 59, y = 51,
               label = "AFFF plume:\nprecursors 70% to 16%\nshort-chain PFCA 4% to 20%",
               size = 2.6, colour = ac[["Burn Building"]], fill = p$bg, label.size = 0.3,
               hjust = 0, lineheight = 0.9, fontface = "bold") +
      # layer 5: point source and area under investigation
      annotate("point", x = bb[1], y = bb[2], shape = 23, size = 5, fill = ac[["Burn Building"]],
               colour = p$ink, stroke = 0.8) +
      geom_label_repel(data = cen, aes(X_coord, Y_coord, label = General_Area, colour = General_Area),
                       size = 2.7, fill = p$bg, label.size = 0, alpha = 0.9, fontface = "bold",
                       box.padding = 0.8, point.padding = 0.4, min.segment.length = 0.2,
                       segment.colour = p$muted, seed = 3, show.legend = FALSE) +
      annotate("text", x = bb[1] - 3, y = bb[2] + 4, label = "AFFF point source", size = 2.7,
               colour = p$ink, hjust = 1, fontface = "bold") +
      scale_fill_manual(values = area_colours(t), guide = "none") +
      scale_colour_manual(values = area_colours(t), guide = "none") +
      coord_equal(xlim = c(0, 106), ylim = c(0, 100), expand = FALSE) +
      labs(title = "Conceptual site model", x = "Site grid X", y = "Site grid Y") +
      theme_pfas(t)
  }, "Fig02a_site_map_csm", 8.5, 8)
}

# ---- study design -----------------------------------------------------------
fig_study_design <- function() {
  # Nine numbered steps in reading order (two rows, left to right), grouped into four phases.
  steps <- data.frame(
    n = 1:9,
    title = c("Non-detects", "Normalization", "Structure", "End-members", "Location check",
              "Labels", "CNN", "Mixtures", "Vacant Land"),
    body = c("MICE with assumed MDLs\nand site covariates", "7 transforms ranked by\nShapiro-Wilk W",
             "UMAP, with PCA\nfor comparison", "Raiche scree tests\nand K-means",
             "Clusters on the UMAP\nand the site map", "Expert versus naive\n(fate and transport)",
             "Three 1-D CNNs,\n5-fold CV x 2", "Canal samples:\nestimated site share",
             "Five lines of evidence\nincl. transport pathway"),
    phase = c("Prepare", "Prepare", "Map and cluster", "Map and cluster", "Map and cluster",
              "Classify", "Classify", "Attribute", "Attribute"),
    x = c(1, 2, 3, 4, 5, 1.5, 2.5, 3.5, 4.5), y = c(2, 2, 2, 2, 2, 1, 1, 1, 1))
  w <- 0.86; h <- 0.62
  arrows <- data.frame(x = c(steps$x[1:4] + w / 2, steps$x[6:8] + w / 2),
                       xend = c(steps$x[2:5] - w / 2, steps$x[7:9] - w / 2),
                       y = c(rep(2, 4), rep(1, 3)), yend = c(rep(2, 4), rep(1, 3)))
  save_both(function(t) {
    p <- PAL[[t]]
    pc <- if (t == "light") c(Prepare = "#3F7CAC", `Map and cluster` = "#2A9D8F",
                              Classify = "#8E6CC2", Attribute = "#E07A3F")
          else c(Prepare = "#6BA3D6", `Map and cluster` = "#3BB8A8", Classify = "#AE93DC", Attribute = "#F08F55")
    tint <- function(col) grDevices::adjustcolor(col, alpha.f = if (t == "light") 0.13 else 0.22)
    steps$fill <- tint(pc[steps$phase]); steps$edge <- pc[steps$phase]
    ggplot() +
      # the wrap from step 5 down to step 6
      annotate("segment", x = 5, xend = 5, y = 2 - h / 2, yend = 1.5, colour = p$ink2, linewidth = 0.5) +
      annotate("segment", x = 5, xend = 1.5, y = 1.5, yend = 1.5, colour = p$ink2, linewidth = 0.5) +
      annotate("segment", x = 1.5, xend = 1.5, y = 1.5, yend = 1 + h / 2 + 0.02, colour = p$ink2,
               linewidth = 0.5, arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
      geom_segment(data = arrows, aes(x, y, xend = xend, yend = yend), colour = p$ink2, linewidth = 0.5,
                   arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
      # side input: fate and transport feeds the labels
      annotate("label", x = 0.3, y = 1, label = "Fate and\ntransport\n(flow path)", size = 2.8,
               fill = tint(pc[["Attribute"]]), colour = p$ink, label.size = 0.4, lineheight = 0.9) +
      annotate("segment", x = 0.56, xend = 1.5 - w / 2, y = 1, yend = 1, colour = p$ink2, linewidth = 0.5,
               linetype = "dashed", arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
      annotate("label", x = 0.25, y = 2, label = "Site data\n328 samples\n43 PFAS", size = 2.8,
               fill = p$bg, colour = p$ink, label.size = 0.4, lineheight = 0.9) +
      annotate("segment", x = 0.47, xend = 1 - w / 2, y = 2, yend = 2, colour = p$ink2, linewidth = 0.5,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
      geom_tile(data = steps, aes(x, y, width = w, height = h), fill = steps$fill, colour = steps$edge,
                linewidth = 0.8) +
      geom_point(data = steps, aes(x - w / 2 + 0.11, y + h / 2 - 0.12), size = 7, colour = steps$edge) +
      geom_text(data = steps, aes(x - w / 2 + 0.11, y + h / 2 - 0.12, label = n), colour = "white",
                fontface = "bold", size = 3.6) +
      geom_text(data = steps, aes(x - w / 2 + 0.22, y + h / 2 - 0.12, label = title), hjust = 0,
                fontface = "bold", size = 3.3, colour = p$ink) +
      geom_text(data = steps, aes(x, y - 0.08, label = body), size = 2.7, colour = p$ink2, lineheight = 0.95) +
      annotate("text", x = c(1.5, 4, 2, 4), y = c(2.45, 2.45, 0.55, 0.55),
               label = c("PREPARE", "MAP AND CLUSTER", "CLASSIFY", "ATTRIBUTE"),
               colour = pc[c("Prepare", "Map and cluster", "Classify", "Attribute")],
               fontface = "bold", size = 3.3) +
      coord_cartesian(xlim = c(0.02, 5.48), ylim = c(0.45, 2.55), expand = FALSE) +
      theme_void() + theme(plot.background = element_rect(fill = p$bg, colour = NA))
  }, "Fig02b_study_design", 11, 4.6)
}

# ---- clusters on the site map ---------------------------------------------------
fig_kmeans_map <- function(d, coords) {
  k <- nlevels(factor(coords$KMeans))
  dd <- cbind(d[, c("X_coord", "Y_coord", "General_Area")], KMeans = coords$KMeans)
  cen <- area_centroids(d)
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(dd, aes(X_coord, Y_coord)) +
      geom_point(aes(colour = KMeans), size = 2, alpha = 0.9, stroke = 0) +
      geom_text(data = cen, aes(X_coord, Y_coord + 6, label = General_Area), size = 2.6,
                colour = p$ink2, fontface = "bold") +
      scale_colour_manual(values = cluster_colours(t, k), name = "K-means cluster") +
      coord_equal(xlim = c(0, 105), ylim = c(0, 100)) +
      labs(title = "Chemistry clusters placed back on the site map", x = "Site grid X", y = "Site grid Y") +
      theme_pfas(t) + guides(colour = guide_legend(override.aes = list(size = 3)))
  }, "Fig09b_kmeans_site_map", 8.5, 7.2)
}

# ---- fingerprint versus distance, canal source split, Vacant Land pathway -------
run_site_questions <- function(d, C, coords) {
  log_msg("site questions: composition with distance, canal sources, Vacant Land pathway")
  P <- closure(C) * 100
  src <- d$General_Area == "Burn Building"
  x0 <- mean(d$X_coord[src]); y0 <- mean(d$Y_coord[src])
  dist_bb <- sqrt((d$X_coord - x0)^2 + (d$Y_coord - y0)^2)
  path <- d$General_Area %in% c("Burn Building", "Downgradient - BB", "Burn Storage")
  br <- c(0, 4, 8, 12, 16, 20, 25, 30, 40)
  band <- cut(dist_bb[path], br, include.lowest = TRUE,
              labels = sprintf("%d-%d", head(br, -1), br[-1]))
  fam <- sapply(names(FAMILIES), function(f) rowSums(P[path, FAMILIES[[f]], drop = FALSE]))
  comp <- aggregate(fam, list(band = band), mean)
  nb <- table(band)
  long <- do.call(rbind, lapply(names(FAMILIES), function(f)
    data.frame(band = comp$band, family = f, pct = comp[[f]])))
  long$family <- factor(long$family, levels = names(FAMILIES))
  long$band <- factor(long$band, levels = levels(band))
  write.csv(comp, file.path(RES, "13_family_composition_by_distance.csv"), row.names = FALSE)
  save_both(function(t) {
    p <- PAL[[t]]
    ggplot(long, aes(band, pct, fill = family)) +
      geom_col(width = 0.8, colour = p$bg, linewidth = 0.3) +
      annotate("text", x = seq_along(levels(band)), y = 103, label = paste0("n=", as.integer(nb)),
               size = 2.7, colour = p$ink2) +
      scale_fill_manual(values = family_colours(t), name = NULL) +
      scale_y_continuous(breaks = seq(0, 100, 25)) +
      labs(x = "Distance from the Burn Building (site grid units)", y = "% of summed PFAS",
           title = "Family composition with distance from the Burn Building",
           subtitle = "Mean family composition of the Burn Building, Downgradient - BB and Burn Storage samples") +
      theme_pfas(t) + theme(legend.position = "top")
  }, "Fig12b_composition_by_distance", 10, 5)

  # upgradient (industrial) contribution to the downgradient canal: an estimate only,
  # from a two end-member PFOS balance (no measured mixing fractions are used)
  canal <- d$General_Area == "Canal - Downgradient"
  pfos <- P[, "PFOS"]
  ref <- function(a) median(pfos[d$General_Area == a])
  pfos_up <- ref("Canal - Upgradient"); pfos_bs <- ref("Burn Storage")
  # the PFOS share of a mixture is weighted by each end-member's summed PFAS, so the
  # balance is solved on loads, not on shares
  tot <- rowSums(C)
  T_up <- median(tot[d$General_Area == "Canal - Upgradient"]); T_bs <- median(tot[d$General_Area == "Burn Storage"])
  sm <- pfos[canal]
  up_est <- T_bs * (sm - pfos_bs) / (T_up * (pfos_up - sm) + T_bs * (sm - pfos_bs))
  up_est <- pmin(pmax(up_est, 0), 1)
  canal_q <- list(
    pfos_share_median = c(canal_upgradient = pfos_up, burn_storage = pfos_bs,
                          canal_downgradient = median(pfos[canal]),
                          upgradient_industry = ref("Upgradient Industry")),
    pfos_balance_upgradient_share = c(median = median(up_est), q25 = unname(quantile(up_est, 0.25)),
                                      q75 = unname(quantile(up_est, 0.75))),
    n = sum(canal),
    pfos_conc_median = c(canal_upgradient = median(d$PFOS[d$General_Area == "Canal - Upgradient"]),
                         burn_storage = median(d$PFOS[d$General_Area == "Burn Storage"]),
                         canal_downgradient = median(d$PFOS[canal])))
  write.csv(data.frame(Sample_ID = d$Sample_ID[canal], pfos_share = pfos[canal],
                       pfos_balance_upgradient_share = up_est),
            file.path(RES, "13_canal_pfos_balance.csv"), row.names = FALSE)
  key_set("canal_upgradient", canal_q)

  # can the plume reach the Vacant Land?
  vl <- d$General_Area == "Vacant Land"
  short <- rowSums(P[, SHORT_PFCA]); prec <- rowSums(P[, c(FAMILIES[["FtS"]], FAMILIES[["ECF precursors"]])])
  med <- function(v, a) median(v[d$General_Area == a])
  cx <- range(d$X_coord[grepl("^Canal", d$General_Area)])
  vl_q <- list(
    vacant_x_range = range(d$X_coord[vl]), canal_x_range = cx,
    vacant_east_of_canal = mean(d$X_coord[vl] > max(cx)),
    dist_bb_median = c(vacant_land = median(dist_bb[vl]), burn_storage = median(dist_bb[d$General_Area == "Burn Storage"])),
    short_pfca_share = c(burn_building = med(short, "Burn Building"), burn_storage = med(short, "Burn Storage"),
                         vacant_land = med(short, "Vacant Land"), upgradient_bb = med(short, "Upgradient - BB")),
    precursor_share = c(burn_building = med(prec, "Burn Building"), burn_storage = med(prec, "Burn Storage"),
                        vacant_land = med(prec, "Vacant Land"), upgradient_bb = med(prec, "Upgradient - BB")),
    pfos_share = c(burn_storage = med(pfos, "Burn Storage"), vacant_land = med(pfos, "Vacant Land"),
                   canal_downgradient = median(pfos[canal])))
  key_set("vacant_pathway", vl_q)
  log_msg(sprintf("canal PFOS balance: median upgradient share %.2f; Vacant Land east of canal %.0f%%",
                  canal_q$pfos_balance_upgradient_share["median"], 100 * vl_q$vacant_east_of_canal))
  list(canal = canal_q, vacant = vl_q, up_est = up_est)
}

# CNN architecture diagram (replaces the architecture table in the report)
fig_cnn_architecture <- function() {
  fam <- FAMILY_OF[ANALYTES]
  save_both(function(t) {
    p <- PAL[[t]]; fc <- family_colours(t)
    inp <- data.frame(x = 1, y = seq(43, 1), fill = unname(fc[fam]))
    # feature maps: 4 of the kernels drawn, each a 43-long strip
    fm <- expand.grid(k = 1:4, i = 1:43); fm$x <- 3 + (fm$k - 1) * 0.55; fm$y <- 44 - fm$i
    set.seed(3); fm$v <- pmax(0, sin(fm$i / 3 + fm$k) + rnorm(nrow(fm), 0, 0.3))
    pl <- expand.grid(k = 1:4, i = 1:21); pl$x <- 6.2 + (pl$k - 1) * 0.55; pl$y <- 33 - pl$i
    set.seed(4); pl$v <- runif(nrow(pl))
    fl <- data.frame(x = 9.3, y = seq(36, 8, length.out = 15))
    hid <- data.frame(x = 11.6, y = seq(32, 12, length.out = 8))
    out <- data.frame(x = 13.9, y = c(26, 18), lab = c("AFFF", "Not AFFF"))
    edges1 <- merge(fl, hid, by = NULL); edges2 <- merge(hid, out, by = NULL)
    ggplot() +
      geom_segment(data = edges1, aes(x.x, y.x, xend = x.y, yend = y.y), colour = p$grid, linewidth = 0.25) +
      geom_segment(data = edges2, aes(x.x, y.x, xend = x.y, yend = y.y), colour = p$grid, linewidth = 0.35) +
      geom_tile(data = inp, aes(x, y, fill = I(fill)), width = 0.7, height = 0.9, colour = p$bg) +
      annotate("rect", xmin = 0.6, xmax = 1.4, ymin = 30.5, ymax = 33.5, fill = NA, colour = "#C0392B", linewidth = 0.9) +
      annotate("segment", x = 1.45, y = 32, xend = 2.65, yend = 32, colour = "#C0392B", linewidth = 0.8,
               arrow = arrow(length = unit(0.12, "cm"))) +
      annotate("text", x = 2.05, y = 33.4, label = "kernel\n(width 3)", size = 2.6, colour = "#C0392B", lineheight = 0.9) +
      geom_tile(data = fm, aes(x, y, alpha = v), fill = p$s[1], width = 0.45, height = 0.9) +
      geom_tile(data = pl, aes(x, y, alpha = v), fill = p$s[2], width = 0.45, height = 0.9) +
      geom_point(data = fl, aes(x, y), shape = 21, size = 2.4, fill = p$s[2], colour = p$ink2) +
      geom_point(data = hid, aes(x, y), shape = 21, size = 4.5, fill = p$s[3], colour = p$ink2) +
      geom_point(data = out, aes(x, y), shape = 21, size = 7, fill = "#C0392B", colour = p$ink2) +
      geom_text(data = out, aes(x + 0.55, y, label = lab), hjust = 0, size = 3.2, colour = p$ink, fontface = "bold") +
      annotate("text", x = c(1, 3.8, 7, 9.3, 11.6, 13.9), y = 46.5, size = 3, colour = p$ink, fontface = "bold", lineheight = 0.9,
               label = c("Input\n43 analytes (CLR)", "Convolution + ReLU\nfeature maps", "Max-pooling\n(43 to 21)",
                         "Flatten", "Dense layer\n+ ReLU", "Output\n(softmax)")) +
      annotate("label", x = 7.6, y = -4.5, size = 2.9, colour = p$ink, fill = p$bg, label.size = 0.25, hjust = 0.5,
               label = paste("CNN-A: 1 conv layer, 8 kernels (width 3), 16 dense neurons: 2,770 weights and biases",
                             "CNN-B: 1 conv layer, 16 kernels (width 5), 32 dense neurons: 10,946",
                             "CNN-C: 2 conv layers, 16 kernels each (width 3), 32 dense neurons: 11,698",
                             "Trained by gradient descent on cross-entropy loss; early stopping on a 20% validation set",
                             sep = "\n")) +
      scale_alpha(range = c(0.15, 1), guide = "none") +
      coord_cartesian(xlim = c(-0.2, 15.6), ylim = c(-8.5, 48.5), expand = FALSE) +
      labs(title = "One-dimensional CNN used to classify AFFF impact", x = NULL, y = NULL) +
      theme_pfas(t) + theme(axis.text = element_blank(), panel.grid.major = element_blank(),
                            panel.grid.minor = element_blank(), axis.line = element_blank())
  }, "Fig06b_cnn_architecture", 11, 6.5)
}
