# Genomic SEM trait-level models on the multivariable LDSC output.
# Usage: Rscript 02_trait_models.R <ldsc_rds> <out_dir> <active_trait> <sedentary_trait>
#   8-trait run on p33:   ... MVPA LST       (6-trait local test: PhysAct Sedentary)
suppressMessages({library(GenomicSEM); library(data.table)})
a <- commandArgs(TRUE); L <- readRDS(a[1]); out <- a[2]; ACT <- a[3]; SED <- a[4]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tr <- colnames(L$S)
run <- function(name, model) {
  r <- tryCatch(usermodel(L, estimation = "DWLS", model = model, std.lv = TRUE, imp_cov = FALSE),
                error = function(e) {message(name, ": ", conditionMessage(e)); NULL})
  if (is.null(r)) return(invisible())
  fwrite(as.data.table(r$results), file.path(out, paste0(name, "_estimates.csv")))
  fwrite(as.data.table(r$modelfit), file.path(out, paste0(name, "_fit.csv")))
  cat("\n==", name, "==\n"); print(r$modelfit)
  print(r$results[, intersect(c("lhs","op","rhs","STD_Genotype","STD_Genotype_SE","p_value"), names(r$results))])
}
# M1: one common factor over all traits (does a single axis explain everything?)
run("M1_common_factor", paste0("F =~ NA*", paste(tr, collapse = " + "), "\nF ~~ 1*F"))

# M3: genetic path/mediation model (saturated): does MD -> CAD run through T2D, BMI, activity, sedentary time?
run("M3_mediation", paste0(
  "T2D ~ a1*MD + BMI\n", ACT, " ~ a2*MD + BMI\n", SED, " ~ a3*MD + BMI\n",
  "CAD ~ c*MD + b1*T2D + b2*", ACT, " + b3*", SED, " + BMI\n",
  ACT, " ~~ ", SED, "\nT2D ~~ ", ACT, "\nT2D ~~ ", SED, "\n",
  "ind_T2D := a1*b1\nind_ACT := a2*b2\nind_SED := a3*b3\n",
  "total := c + a1*b1 + a2*b2 + a3*b3\nprop_mediated := (a1*b1 + a2*b2 + a3*b3)/(c + a1*b1 + a2*b2 + a3*b3)\n"))

# M4: MD -> CAD with and without activity traits (attenuation)
run("M4a_MD_CAD_adjBMI_T2D", "CAD ~ MD + BMI + T2D")
run("M4b_MD_CAD_adj_all", paste0("CAD ~ MD + BMI + T2D + ", ACT, " + ", SED))
