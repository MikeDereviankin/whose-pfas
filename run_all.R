# Whose PFAS? Full workflow: raw data to every table and figure.
#   Rscript run_all.R        (from the repository root; about 25 minutes)

source("R/00_setup.R")
source("R/01_impute.R")
source("R/02_normalize.R")
source("R/03_dimred.R")
source("R/04_clusters.R")
source("R/05_fate_transport.R")
source("R/cnn.R")
source("R/06_cnn.R")
source("R/07_mixtures_vacant.R")
source("R/08_site_and_design.R")

t0 <- Sys.time()
d <- load_site()
log_msg(nrow(d), " samples, ", length(ANALYTES), " analytes")

fig_pfas_primer()
fig_cnn_architecture()
fig_site_map(d)
fig_study_design()
imp  <- run_impute(d)
fig_example_fingerprints(d, imp$conc)
nrm  <- run_normalize(imp$conc)
X    <- nrm$X
Xsp  <- sqrt(closure(as.matrix(d[ANALYTES])) * 100)   # input of the presentation UMAP
dr   <- run_dimred(d, X, Xsp)
cl   <- run_clusters(d, X, dr$coords)
ft   <- run_fate_transport(d, imp$conc, cl$coords)
sq   <- run_site_questions(d, imp$conc, cl$coords)
fig_kmeans_map(d, cl$coords)
cn   <- run_cnn(d, X, cl$coords)
mv   <- run_mixtures_vacant(d, imp$conc, cl$coords, cn, cl, sq)

json_safe <- function(x) {
  if (inherits(x, "table")) return(as.list(setNames(as.numeric(x), names(x))))
  if (is.data.frame(x)) return(do.call(data.frame, c(lapply(x, function(col)
    if (is.matrix(col)) as.data.frame(col) else col), check.names = FALSE)))
  if (is.list(x)) return(lapply(x, json_safe))
  x
}
key <- lapply(as.list(KEY), json_safe)
write_json(key, file.path(RES, "key_numbers.json"), auto_unbox = TRUE, pretty = TRUE,
           digits = 4, force = TRUE)
writeLines(capture.output(sessionInfo()), file.path(RES, "sessionInfo.txt"))
log_msg("finished in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
