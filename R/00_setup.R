# Shared setup: packages, paths, analyte families, colours and plot themes.

suppressPackageStartupMessages({
  library(mice)
  library(uwot)
  library(cluster)
  library(nFactors)
  library(vegan)
  library(FNN)
  library(mclust)      # adjustedRandIndex
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(jsonlite)
})

# scripts are run from the repository root (see run_all.R)
ROOT <- getwd()
if (!file.exists(file.path(ROOT, "data", "PFAS_AFFF_Site_v5.csv")))
  stop("Run from the repository root: Rscript run_all.R")
DATA_FILE <- file.path(ROOT, "data", "PFAS_AFFF_Site_v5.csv")
PRES_UMAP_FILE <- file.path(ROOT, "data", "presentation_umap_v5.csv")
RES <- file.path(ROOT, "results")
FIG <- file.path(ROOT, "figures")
dir.create(RES, showWarnings = FALSE)
dir.create(FIG, showWarnings = FALSE)
dir.create(file.path(FIG, "dark"), showWarnings = FALSE)

SEED <- 714

FAMILIES <- list(
  "PFCA"           = c("PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA",
                       "PFUnDA", "PFDoDA", "PFTrDA", "PFTeDA"),
  "PFSA"           = c("PFBS", "PFPeS", "PFHxS", "PFHpS", "PFOS", "PFNS", "PFDS"),
  "FtS"            = c("4:2 FtS", "6:2 FtS", "8:2 FtS", "10:2 FtS"),
  "ECF precursors" = c("FOSA", "N-MeFOSA", "N-EtFOSA", "N-MeFOSE", "N-EtFOSE",
                       "MeFOSAA", "EtFOSAA"),
  "FTCA/FTUCA"     = c("4:2 FTCA", "6:2 FTCA", "8:2 FTCA", "6:2 FTUCA", "8:2 FTUCA",
                       "10:2 FTUCA"),
  "Replacements"   = c("HFPO-DA", "PFMPA", "PFMBA", "DONA", "9Cl-PF3ONS",
                       "11Cl-PF3OUdS", "PFECHS", "ADONA")
)
ANALYTES <- unlist(FAMILIES, use.names = FALSE)
FAMILY_OF <- setNames(rep(names(FAMILIES), lengths(FAMILIES)), ANALYTES)
SHORT_PFCA <- c("PFBA", "PFPeA", "PFHxA", "PFHpA")
AFFF_MARKERS <- c(FAMILIES[["FtS"]], FAMILIES[["ECF precursors"]], FAMILIES[["FTCA/FTUCA"]])

AREAS <- c("Burn Building", "Downgradient - BB", "Burn Storage", "Canal - Downgradient",
           "Canal - Upgradient", "Upgradient Industry", "Retention Pond",
           "Upgradient - BB", "Vacant Land")

# Site knowledge (conceptual site model) used to label AFFF impact.
# Burn Building is the point source; Downgradient - BB and Burn Storage sit on its
# flow path toward the canal. Upgradient areas and the upgradient canal are not on it.
# Vacant Land is the area under investigation and is never used for training.
AFFF_AREAS     <- c("Burn Building", "Downgradient - BB", "Burn Storage")
NOT_AFFF_AREAS <- c("Canal - Upgradient", "Upgradient Industry", "Retention Pond",
                    "Upgradient - BB")

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---- colours (validated categorical palette, light and dark steps) ----------
PAL <- list(
  light = list(bg = "#fcfcfb", ink = "#0b0b0b", ink2 = "#52514e", muted = "#898781",
               grid = "#e1e0d9", axis = "#c3c2b7", neutral = "#b9b8b1",
               s = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4",
                     "#008300", "#6250d6", "#e34948")),
  dark  = list(bg = "#1B2233", ink = "#EEF1F6", ink2 = "#A3ADC2", muted = "#8a93a8",
               grid = "#2C3651", axis = "#3A4663", neutral = "#5b6680",
               s = c("#3987e5", "#d95926", "#199e70", "#c98500", "#d55181",
                     "#0ca30c", "#9085e9", "#e66767"))
)
# Area colours follow the conceptual site model: warm colours along the AFFF flow path
# (source to Burn Storage), a muted slate for the downgradient canal (all mixtures),
# cool colours upgradient, and violet for the Vacant Land under investigation.
AREA_COLS <- list(
  light = c("Burn Building" = "#B83A4B", "Downgradient - BB" = "#E07A3F", "Burn Storage" = "#E3B23C",
            "Canal - Downgradient" = "#8FA3A8", "Canal - Upgradient" = "#2A9D8F",
            "Upgradient Industry" = "#3D5A98", "Retention Pond" = "#6FB1E0",
            "Upgradient - BB" = "#7FB069", "Vacant Land" = "#9B5DE5"),
  dark  = c("Burn Building" = "#E05A6B", "Downgradient - BB" = "#F08F55", "Burn Storage" = "#F0C75A",
            "Canal - Downgradient" = "#9AAAB0", "Canal - Upgradient" = "#3BB8A8",
            "Upgradient Industry" = "#7E97DB", "Retention Pond" = "#7FC2EE",
            "Upgradient - BB" = "#93C47D", "Vacant Land" = "#B48AF0"))
area_colours <- function(t) AREA_COLS[[t]][AREAS]

# Family colours follow the transformation chain: precursors warm (FtS, ECF), the
# FTCA intermediates gold, terminal acids cool (PFSA, PFCA), replacements neutral.
FAMILY_COLS <- list(
  light = c("PFCA" = "#2A9D8F", "PFSA" = "#264653", "FtS" = "#E76F51",
            "ECF precursors" = "#F4A261", "FTCA/FTUCA" = "#E9C46A", "Replacements" = "#8D99AE"),
  dark  = c("PFCA" = "#3FBFAF", "PFSA" = "#6FA3BF", "FtS" = "#F08A70",
            "ECF precursors" = "#F7B57D", "FTCA/FTUCA" = "#EFD38A", "Replacements" = "#A9B3C6"))
family_colours <- function(t) FAMILY_COLS[[t]][names(FAMILIES)]

CLUSTER_COLS <- list(light = c("#E07A5F", "#3D405B", "#81B29A", "#F2B134", "#9B5DE5", "#6FB1E0"),
                     dark  = c("#EE9478", "#A3A8D6", "#94C9AE", "#F5C25B", "#B48AF0", "#7FC2EE"))
cluster_colours <- function(t, k) setNames(CLUSTER_COLS[[t]][seq_len(k)], paste0("C", seq_len(k)))

theme_pfas <- function(t = "light", base = 11) {
  p <- PAL[[t]]
  theme_minimal(base_size = base) +
    theme(plot.background = element_rect(fill = p$bg, colour = NA),
          panel.background = element_rect(fill = p$bg, colour = NA),
          panel.grid.major = element_line(colour = p$grid, linewidth = 0.3),
          panel.grid.minor = element_blank(),
          axis.text = element_text(colour = p$ink2),
          axis.title = element_text(colour = p$ink2),
          axis.line = element_line(colour = p$axis, linewidth = 0.3),
          plot.title = element_text(colour = p$ink, face = "bold", size = base + 1),
          plot.subtitle = element_text(colour = p$ink2),
          strip.text = element_text(colour = p$ink, face = "bold"),
          legend.text = element_text(colour = p$ink2),
          legend.title = element_text(colour = p$ink2),
          legend.background = element_rect(fill = p$bg, colour = NA),
          legend.key = element_rect(fill = p$bg, colour = NA),
          plot.title.position = "plot")
}

save_both <- function(build, name, w, h) {
  for (t in c("light", "dark")) {
    g <- build(t)
    if (inherits(g, "patchwork"))
      g <- g + plot_annotation(theme = theme(plot.background = element_rect(fill = PAL[[t]]$bg, colour = NA)))
    out <- if (t == "light") file.path(FIG, paste0(name, ".png")) else
      file.path(FIG, "dark", paste0(name, ".png"))
    ggsave(out, g, width = w, height = h, dpi = 300, bg = PAL[[t]]$bg)
  }
  invisible(NULL)
}

log_msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

load_site <- function() {
  d <- read.csv(DATA_FILE, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(all(ANALYTES %in% names(d)))
  d$General_Area <- factor(d$General_Area, levels = AREAS)
  # treat every sample as a field sample of unknown make-up: the simulation's
  # pure/mixed flags and mixing fractions are not used anywhere in the workflow
  d$Source_Type <- NULL; d$Mix_Alpha <- NULL
  d
}

closure <- function(X) X / rowSums(X)

# key numbers collected across scripts and written once at the end
KEY <- new.env()
key_set <- function(name, value) assign(name, value, envir = KEY)

# ---- the presentation UMAP, drawn as in the presentation -----------------------
# The embedding is read from data/presentation_umap_v5.csv (columns V1, V2, V3).
# The presentation shows it with V3 on the horizontal axis and V2 on the vertical.
umap_plot <- function(t, coords, colour_col, values, legend_title, title, continuous = FALSE) {
  p <- PAL[[t]]
  g <- ggplot(coords, aes(PresV3, PresV2)) +
    geom_point(aes(colour = .data[[colour_col]]), size = 1.9, alpha = 0.9, stroke = 0) +
    labs(title = title, x = "UMAP 3 (V3)", y = "UMAP 2 (V2)") + coord_equal() + theme_pfas(t)
  if (continuous) g + values + labs(colour = legend_title)
  else g + scale_colour_manual(values = values, name = legend_title, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 3)))
}
