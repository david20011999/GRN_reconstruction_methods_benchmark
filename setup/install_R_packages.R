#!/usr/bin/env Rscript
#
# Installs the R packages used by the pipeline:
#   * simulation and the competing method: ssemQr (and its dependencies)
#   * post-processing and figures: analyisis/*.R
#
#   Rscript setup/install_R_packages.R
#
# Writes setup/R_sessionInfo.txt with the installed versions. Versions used to
# prepare the pipeline: R 4.5.1, ssemQr 0.1.2, fssemR 0.1.8, qtl 1.74,
# igraph 2.3.4, network 1.20.0, ggnetwork 0.5.14, Matrix 1.7.3.

options(repos = c(CRAN = "https://cloud.r-project.org"))

needed <- c(
  # simulation / ssemQr
  "fssemR", "qtl", "igraph", "network", "ggnetwork", "Matrix", "mvtnorm",
  # analysis scripts (analyisis/*.R)
  "readxl", "dplyr", "tidyr", "ggplot2", "patchwork", "scales",
  # installation helper
  "remotes"
)
missing_pkgs <- setdiff(needed, rownames(installed.packages()))
if (length(missing_pkgs)) install.packages(missing_pkgs)

# ssemQr: CRAN first; if it is not available there (archived), install it from
# the authors' repository.
if (!requireNamespace("ssemQr", quietly = TRUE)) {
  try(install.packages("ssemQr"), silent = TRUE)
}
if (!requireNamespace("ssemQr", quietly = TRUE)) {
  remotes::install_github("Ivis4ml/ssemQr")
}
if (!requireNamespace("fssemR", quietly = TRUE)) {
  remotes::install_github("Ivis4ml/fssemR")
}

still_missing <- setdiff(c(needed, "ssemQr"), rownames(installed.packages()))
if (length(still_missing)) {
  stop("Could not install: ", paste(still_missing, collapse = ", "))
}

out <- file.path(dirname(sub("^--file=", "",
                             grep("^--file=", commandArgs(FALSE), value = TRUE)[1])),
                 "R_sessionInfo.txt")
suppressPackageStartupMessages(
  invisible(lapply(c("ssemQr", "fssemR", "qtl", "igraph", "network",
                     "ggnetwork", "Matrix"), library, character.only = TRUE)))
writeLines(capture.output(sessionInfo()), out)
cat("R packages ready. Versions written to", out, "\n")
