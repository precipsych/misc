#!/bin/bash
# Offline install of GenomicSEM + CRAN dependencies into ./Rlib (run once, on a node with your R module loaded)
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p Rlib; export R_LIBS_USER="$PWD/Rlib"
Rscript - <<'R'
lib <- "Rlib"; .libPaths(c(lib, .libPaths()))
deps <- readLines("R_packages/cran_dependencies.txt")
have <- rownames(installed.packages())
tars <- list.files("R_packages", "\\.tar\\.gz$", full.names = TRUE)
pick <- function(p) tars[grepl(paste0("^", p, "_[0-9]"), basename(tars))][1]
# install in dependency order by repeated passes
todo <- setdiff(deps, have)
for (pass in 1:6) {
  if (!length(todo)) break
  for (p in todo) try(install.packages(pick(p), repos = NULL, type = "source", lib = lib, quiet = TRUE), silent = TRUE)
  todo <- setdiff(deps, rownames(installed.packages(lib.loc = .libPaths())))
}
if (length(todo)) stop("Not installed: ", paste(todo, collapse = ", "))
install.packages(list.files("R_packages", "^GenomicSEM.*tar.gz$", full.names = TRUE), repos = NULL, type = "source", lib = lib)
library(GenomicSEM); cat("GenomicSEM OK\n")
R
