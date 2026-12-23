#!/usr/bin/env Rscript
# CONTRACTS 5d-vii: run MelonnPan and MIMOSA2 on the exported Yachida inputs.
# Run from the benchmark directory (it holds inputs/, mimosa2_src/ and Rlib/):
#   Rscript --vanilla run_benchmark_v3.R
# Installs missing packages into ./Rlib, then writes outputs/ and outputs/sessionInfo.txt.
# A tool that fails is reported with its error and the other still runs (5d-vii(5)).

lib <- normalizePath("Rlib", mustWork = FALSE)
dir.create(lib, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
Sys.setenv(R_LIBS_USER = lib, R_LIBS = lib)   # inherited by parallel workers
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
dir.create("outputs", showWarnings = FALSE)
log <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

need <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) { log("installing: ", paste(miss, collapse = ", ")); install.packages(miss, lib = lib) }
}
bioc <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    need("BiocManager")
    BiocManager::install(miss, lib = lib, update = FALSE, ask = FALSE)
  }
}

# ---------------------------------------------------------------- MelonnPan
melonnpan_done <- file.exists("outputs/melonnpan/MelonnPan_Training_Summary.txt")
if (melonnpan_done) log("MelonnPan outputs already present: skipping MelonnPan")
melonnpan_ok <- if (melonnpan_done) TRUE else tryCatch({
  need(c("plyr", "dplyr", "glmnet", "foreach", "getopt", "doParallel", "vegan", "data.table",
         "ggplot2", "AssocTests", "optparse", "tibble"))
  # AssocTests (used only by melonnpan.predict, not by training) has left CRAN. Try its last
  # archived release so MelonnPan installs unmodified; if that fails, install MelonnPan with
  # that one unused dependency dropped (recorded in benchmark/PATCHES.md).
  if (!requireNamespace("AssocTests", quietly = TRUE)) {
    need(c("cluster", "combinat", "fExtremes", "mvtnorm"))
    try(install.packages("https://cran.r-project.org/src/contrib/Archive/AssocTests/AssocTests_1.0-1.tar.gz",
                         repos = NULL, type = "source", lib = lib))
  }
  if (!requireNamespace("melonnpan", quietly = TRUE)) {
    tgz <- file.path(tempdir(), "melonnpan.tar.gz")
    download.file("https://github.com/biobakery/melonnpan/archive/refs/heads/master.tar.gz", tgz)
    src <- file.path(tempdir(), "mp"); untar(tgz, exdir = src)
    pkg <- list.dirs(src, recursive = FALSE)[1]
    if (!requireNamespace("AssocTests", quietly = TRUE)) {
      log("AssocTests unavailable: installing MelonnPan without it (predict-only dependency)")
      d <- readLines(file.path(pkg, "DESCRIPTION"))
      writeLines(sub(", AssocTests", "", d, fixed = TRUE), file.path(pkg, "DESCRIPTION"))
    }
    install.packages(pkg, repos = NULL, type = "source", lib = lib)
  }
  log("MelonnPan installed; AssocTests present: ", requireNamespace("AssocTests", quietly = TRUE))
  library(melonnpan)
  metag <- read.delim("inputs/melonnpan_metag.tsv", row.names = 1, check.names = FALSE)
  metab <- read.delim("inputs/melonnpan_metab.tsv", row.names = 1, check.names = FALSE)
  stopifnot(identical(rownames(metag), rownames(metab)))
  log("MelonnPan: ", nrow(metag), " samples, ", ncol(metag), " species, ", ncol(metab), " targets")
  dir.create("outputs/melonnpan", showWarnings = FALSE)
  melonnpan.train(metab = metab, metag = metag, output = "outputs/melonnpan", cores = 4,
                  seed = 1234, no.transform.metab = TRUE)
  log("MelonnPan done: ", paste(list.files("outputs/melonnpan"), collapse = ", "))
  TRUE
}, error = function(e) { log("MelonnPan FAILED: ", conditionMessage(e)); writeLines(conditionMessage(e), "outputs/melonnpan_error.txt"); FALSE })

# ---------------------------------------------------------------- MIMOSA2
mimosa_ok <- tryCatch({
  need(c("data.table", "gtools", "RColorBrewer", "Rfit", "cowplot", "vegan", "stringr",
         "reshape2", "permute", "Rcpp", "ggplot2", "ggnetwork", "network", "R.matlab",
         "biomartr", "webchem", "devtools"))
  bioc(c("Biostrings", "qvalue"))
  if (!requireNamespace("mimosa", quietly = TRUE))
    install.packages("mimosa2_src", repos = NULL, type = "source", lib = lib)
  library(mimosa)
  library(data.table)
  cfg <- fread("inputs/mimosa2_config.txt", header = FALSE)
  log("MIMOSA2: config\n", paste(capture.output(print(cfg)), collapse = "\n"))
  res <- run_mimosa2(cfg)
  log("MIMOSA2 returned: ", paste(names(res), collapse = ", "))
  for (nm in names(res)) {
    x <- res[[nm]]
    if (is.data.frame(x)) fwrite(as.data.table(x), file.path("outputs", paste0("mimosa2_", nm, ".tsv")), sep = "\t")
  }
  saveRDS(res, "outputs/mimosa2_result.rds")
  TRUE
}, error = function(e) { log("MIMOSA2 FAILED: ", conditionMessage(e)); writeLines(conditionMessage(e), "outputs/mimosa2_error.txt"); FALSE })

writeLines(capture.output(sessionInfo()), "outputs/sessionInfo.txt")
log("finished: melonnpan=", melonnpan_ok, " mimosa2=", mimosa_ok)
