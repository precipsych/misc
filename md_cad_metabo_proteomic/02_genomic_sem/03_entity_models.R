# Per-protein / per-metabolite Genomic SEM models, one SLURM array task per batch.
# Usage: Rscript 03_entity_models.R <config.R> <family: protein|metabolite> <batch_index (1-based)>
# For each entity E (protein or metabolite), standardised genetic estimates from two saturated path models:
#   M_MD : E ~ a*MD + BMI + T2D ;  CAD ~ c*MD + b*E + BMI + T2D ;  ind = a*b
#          a = MD association with E independent of BMI/T2D genetics ("MD-specific", GWAS-by-subtraction analogue)
#          b = E association with CAD given MD, BMI, T2D ; ind = genetic "mediation" of MD -> CAD through E
#   M_ACT: E ~ m*MD + a1*ACT + a2*SED + BMI + T2D ; CAD ~ MD + ACT + SED + b*E + BMI + T2D ; ind1 = a1*b, ind2 = a2*b
#          a1/a2 = activity / sedentary associations with E independent of MD and cardiometabolic genetics
# These are genetic (co)variance decompositions, not causal estimates; pair them with MR for direction.
suppressMessages({library(GenomicSEM); library(data.table)})
a <- commandArgs(TRUE); source(a[1]); fam <- a[2]; b <- as.integer(a[3])
ents <- readLines(if (fam == "protein") PROTEIN_LIST else METABOLITE_LIST)
ents <- ents[nzchar(ents)]
idx <- split(seq_along(ents), ceiling(seq_along(ents) / BATCH_SIZE))
if (b > length(idx)) stop("batch index > number of batches (", length(idx), ")")
ents <- ents[idx[[b]]]
efile <- if (fam == "protein") vapply(ents, function(e) entity_file(PROTEIN_DIR, PROTEIN_PATTERN, e), "") else
  vapply(ents, function(e) entity_file(METABOLITE_DIR, METABOLITE_PATTERN, e), "")
ok <- !is.na(efile); if (any(!ok)) message("Missing: ", paste(ents[!ok], collapse = ", "))
ents <- ents[ok]; efile <- unname(efile[ok])
if (!length(ents)) stop("no input files found for this batch")
core <- c("BMI", "CAD", "MD", "T2D", ACT, SED)
cfile <- TRAIT_FILES[core]
safe <- sprintf("E%03d", seq_along(ents))           # lavaan-safe names
nm <- c(core, safe)
outdir <- file.path(OUT_DIR, fam); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tag <- sprintf("%s_batch%03d", fam, b)
rds <- file.path(outdir, paste0(tag, "_ldsc.rds"))
if (file.exists(rds) && identical(colnames(readRDS(rds)$S), nm)) {
  L <- readRDS(rds)                                  # resume: reuse finished LDSC for this batch
} else {
  L <- ldsc(traits = c(cfile, efile), sample.prev = rep(NA, length(nm)), population.prev = rep(NA, length(nm)),
            ld = LD_DIR, wld = LD_DIR, trait.names = nm, ldsc.log = file.path(outdir, tag))
  saveRDS(L, rds)
}

subset_cov <- function(L, keep) {
  k <- ncol(L$S); id <- matrix(0L, k, k); id[lower.tri(id, diag = TRUE)] <- seq_len(k * (k + 1) / 2)
  id[upper.tri(id)] <- t(id)[upper.tri(id)]
  s <- match(keep, colnames(L$S)); sub <- id[s, s]; v <- sub[lower.tri(sub, diag = TRUE)]
  out <- L
  for (f in names(L)) {
    x <- L[[f]]
    if (is.matrix(x) && all(dim(x) == c(k, k))) out[[f]] <- x[s, s, drop = FALSE]
    else if (is.matrix(x) && all(dim(x) == length(id[lower.tri(id, diag = TRUE)]))) out[[f]] <- x[v, v, drop = FALSE]
    else if (is.matrix(x) && nrow(x) == 1 && ncol(x) == k * (k + 1) / 2) out[[f]] <- x[, v, drop = FALSE]
    else if (is.numeric(x) && is.null(dim(x)) && length(x) == k * (k + 1) / 2) out[[f]] <- x[v]
  }
  out
}
fit <- function(Ls, model) {
  w <- character(0)
  r <- withCallingHandlers(tryCatch(usermodel(Ls, estimation = "DWLS", model = model, std.lv = TRUE, imp_cov = FALSE),
         error = function(e) list(err = conditionMessage(e))),
         warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (!is.null(r$err)) return(list(err = r$err))
  if (is.null(r$results) || !nrow(r$results)) return(list(err = paste("no results;", paste(w, collapse = " | "))))
  conv <- !any(grepl("converge", w))
  list(est = as.data.table(r$results), fit = cbind(as.data.table(r$modelfit), converged = conv,
       warnings = substr(paste(unique(w), collapse = " | "), 1, 500)))
}
models <- list(
  M_MD  = "E ~ a*MD + BMI + T2D\nCAD ~ c*MD + b*E + BMI + T2D\nind := a*b\ntotal := c + a*b\nprop := a*b/(c + a*b)",
  M_ACT = sprintf(paste0("E ~ m*MD + a1*%1$s + a2*%2$s + BMI + T2D\nCAD ~ MD + %1$s + %2$s + b*E + BMI + T2D\n",
                         "ind_act := a1*b\nind_sed := a2*b"), ACT, SED))
res <- list(); fits <- list()
for (i in seq_along(ents)) {
  Ls <- subset_cov(L, c(core, safe[i]))
  colnames(Ls$S) <- rownames(Ls$S) <- sub(safe[i], "E", colnames(Ls$S), fixed = TRUE)
  for (m in names(models)) {
    r <- suppressWarnings(fit(Ls, models[[m]]))
    if (!is.null(r$err)) { fits[[length(fits) + 1]] <- data.table(entity = ents[i], model = m, error = r$err); next }
    e <- r$est[(lhs == "E" & op == "~") | op == ":=" | (lhs == "CAD" & op == "~")]
    res[[length(res) + 1]] <- cbind(entity = ents[i], model = m, e)
    fits[[length(fits) + 1]] <- cbind(entity = ents[i], model = m, r$fit, error = NA_character_)
  }
}
# also keep the entity's plain rg with every core trait from this LDSC run
k <- ncol(L$S); Sm <- L$S; dimnames(Sm) <- list(nm, nm); sd <- sqrt(pmax(diag(Sm), 0)); R <- Sm / outer(sd, sd)
rg <- rbindlist(lapply(seq_along(ents), function(i) data.table(entity = ents[i], trait = core,
                rg = R[safe[i], core], h2_obs = Sm[safe[i], safe[i]])))
fwrite(rbindlist(res, fill = TRUE), file.path(outdir, paste0(tag, "_estimates.csv")))
fwrite(rbindlist(fits, fill = TRUE), file.path(outdir, paste0(tag, "_fit.csv")))
fwrite(rg, file.path(outdir, paste0(tag, "_rg.csv")))
cat("done", tag, length(ents), "entities\n")
