# Step 7: MR mediation X -> M -> Y by multivariable MR (MVMR) for every trait pair in MED_PAIRS.
#   candidates per pair: proteins / metabolites with X -> M (analysis A) and M -> Y (analysis B) both p < MED_P,
#               plus the other non-UKB traits (e.g. T2D, BMI for MD -> CAD). X, M and Y come from
#               non-overlapping samples (except M with itself), so standard two-sample MVMR applies.
#   metabolites: the 249 NMR measures are highly correlated, so only ONE metabolite per cluster is tested
#               (clusters from step 5, mr/metabolite_clusters.tsv): the member with the strongest X->M and M->Y evidence.
#   (1) single-mediator MVMR, per M: instruments = X U M instruments, jointly LD-clumped on min(p);
#       MVMR-IVW Y ~ X + M -> direct X effect and M effect adjusted for X; indirect = a * b (a = univariable X -> M,
#       b = MVMR M effect), delta-method SE; proportion mediated = indirect / total (total = univariable X -> Y).
#       Single-mediator indirect effects of correlated mediators overlap: do NOT add them up.
#   (2) joint MVMR per pair: Y ~ X + mediators of a set together (greedy, conditional F >= JOINT_MIN_F for every
#       mediator); mediated share = 1 - direct / total and sum(a_k * b_k) / total.
#   protein modules (step 5): proteins acting together; one mediator = the sign-aligned mean of the members' effects,
#       instrumented by the members' cis-pQTLs together (several independent loci -> stronger than any single protein).
#       It tests whether shifting the module as a whole lies on the X -> Y path; it cannot say which member matters.
#       sets: "traits" (other non-UKB traits), "proteins" / "protein_modules" / "metabolites" (mediators with single-MVMR indirect p < 0.05,
#       at most JOINT_MAX each, strongest first; metabolites one per cluster), "all" (the sets together).
#       Conditional F uses gencov = 0 (exposures from separate samples; protein and metabolite mediators both come
#       from UKB, so in "all" the conditional F between them is approximate).
# Usage: Rscript 07_mediation.R config.R      (pairs: env MR_MED_PAIRS="MD:CAD,BMI:CAD,...")
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R")); suppressMessages(library(MVMR))
PAIRS <- strsplit(strsplit(Sys.getenv("MR_MED_PAIRS", MED_PAIRS), ",")[[1]], ":")
MED_P <- as.numeric(Sys.getenv("MR_MED_P", "0.05"))
id <- file.path(OUT_DIR, "instruments"); xd <- file.path(OUT_DIR, "extract")
od <- file.path(OUT_DIR, "mediation"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
rf <- readRDS(file.path(id, "union_ref_freq.rds"))
num <- function(d) { for (cc in intersect(c("BETA", "SE", "P", "N", "EAF"), names(d))) if (!is.numeric(d[[cc]])) set(d, j = cc, value = suppressWarnings(as.numeric(d[[cc]]))); d }
rd <- function(...) { f <- file.path(...); if (file.exists(f)) fill_eaf(num(readRDS(f)), rf) else NULL }
mr <- fread(file.path(OUT_DIR, "mr", "mr_all.tsv.gz"))
clf <- file.path(OUT_DIR, "mr", "metabolite_clusters.tsv")
cl <- if (file.exists(clf)) fread(clf) else data.table(metabolite = character(), cluster = character())
# protein modules (step 5, mr/protein_modules.tsv): module score = sign-aligned mean of the members' effects; instruments =
# all members' cis instruments (at its own cis-pQTL a member alone moves the score: beta_k / K), one per 1 Mb. Built once, reused across pairs.
pmf <- file.path(OUT_DIR, "mr", "protein_modules.tsv")
PMOD <- if (file.exists(pmf)) fread(pmf)[n_members <= PROT_MODULE_MAX] else data.table(protein = character(), cluster = character(), sign = numeric(), source = character())
if (!"source" %in% names(PMOD)) PMOD[, source := "data"]
MODC <- list()
get_module <- function(mod) {
  if (mod %in% names(MODC)) return(MODC[[mod]])
  d <- PMOD[cluster == mod]; r <- NULL
  ext <- lapply(d$protein, function(p) rd(xd, "protein", paste0(p, ".rds"))); ok <- !vapply(ext, is.null, TRUE)
  if (sum(ok) >= 2) {
    own <- lapply(d$protein[ok], function(p) rd(id, "protein", paste0(p, ".rds"))$SNP)
    x <- module_score(ext[ok], d$sign[ok], own)
    cs <- x[SNP %in% unlist(own) & P < GWS_P]
    # instrument owner = first member whose own instrument list holds the SNP
    mem <- d$protein[ok]; cs[, owner := mem[vapply(SNP, function(s) which(vapply(own, function(o) s %in% o, TRUE))[1], 1L)]]
    # each member's own instruments are already LD-clumped, so all of them are kept (pruning to one SNP per region turned
    # a member into a one-SNP Wald ratio, often its outcome-GWS SNP). Across members, a SNP is dropped if a stronger SNP
    # of a DIFFERENT member lies within 1 Mb (neighbouring genes, e.g. CELA2A/CELA3A, share cis regions).
    # fit_mvmr LD-clumps again jointly.
    cs <- cs[order(P)][, `:=`(c_ = as.character(CHR), p_ = as.numeric(POS))]; kp <- logical(nrow(cs))
    for (j in seq_len(nrow(cs))) { pv <- seq_len(j - 1)
      kp[j] <- !any(kp[pv] & cs$owner[pv] != cs$owner[j] & cs$c_[pv] == cs$c_[j] & abs(cs$p_[pv] - cs$p_[j]) < 1e6) }
    i <- merge(x[SNP %in% cs$SNP[kp]], cs[, .(SNP, owner)], by = "SNP")
    r <- list(i = i, x = x, members = paste(d$protein[ok], collapse = " "))
  }
  MODC[mod] <<- list(r); r
}
uni <- function(inst, out) { h <- harmonise(inst, out[SNP %in% inst$SNP]); r <- mr_all(h$bx, h$sx, h$by, h$sy, nboot = 0); r[c("nsnp", "b", "se", "p")] }

# MVMR of Y on X + mediators (list of data.tables: instruments iM, extracts xM); returns per-term estimates + fit info
fit_mvmr <- function(iE, xE, xY, iMs, xMs, pcor = NULL) {
  k <- length(iMs); nm <- c("X", paste0("M", seq_len(k)))
  snps <- unique(c(iE$SNP, unlist(lapply(iMs, `[[`, "SNP"))))
  ex <- c(list(xE), xMs)
  pj <- Reduce(function(u, v) merge(u, v, by = "SNP", all = TRUE),
               lapply(seq_along(ex), function(j) { u <- ex[[j]][SNP %in% snps & !duplicated(SNP), .(SNP, P)]; setnames(u, "P", paste0("p", j)); u }))
  pj[, P := do.call(pmin, c(.SD, na.rm = TRUE)), .SDcols = patterns("^p")]
  keep <- clump(pj[!is.na(P), .(SNP, P)], 1, CLUMP_R2, CLUMP_KB)$SNP
  e <- xE[SNP %in% keep & !duplicated(SNP)]
  d <- e[, .(SNP, bX = BETA, sX = SE)]
  for (j in seq_len(k)) {
    h <- harmonise(e, xMs[[j]][!duplicated(SNP)])
    u <- h[, .(SNP, b = by, s = sy)]; setnames(u, c("b", "s"), paste0(c("b", "s"), nm[j + 1])); d <- merge(d, u, by = "SNP")
  }
  hY <- harmonise(e, xY[!duplicated(SNP)]); d <- merge(d, hY[, .(SNP, bY = by, sY = sy)], by = "SNP")
  if (nrow(d) < k + 3) return(list(ok = FALSE, nsnp = nrow(d)))
  B <- as.matrix(d[, paste0("b", nm), with = FALSE]); S <- as.matrix(d[, paste0("s", nm), with = FALSE])
  fit <- lm(d$bY ~ 0 + B, weights = 1 / d$sY^2); sm <- summary(fit)
  cf <- sm$coefficients; sc <- max(1, sm$sigma); se <- cf[, 2] / sm$sigma * sc
  fm <- tryCatch(format_mvmr(BXGs = B, BYG = d$bY, seBXGs = S, seBYG = d$sY, RSID = d$SNP), error = function(e) NULL)
  quiet <- function(expr) { r <- NULL; invisible(capture.output(r <- suppressWarnings(suppressMessages(expr)))); r }   # MVMR prints its tables
  # gencov: 0 for exposures from separate samples; with pcor (exposure-exposure correlation of the SNP-effect errors,
  # e.g. two UKB omics measures) the per-SNP covariance pcor * se_i * se_j (MVMR::phenocov_mvmr)
  gc <- if (!is.null(pcor) && any(pcor[upper.tri(pcor)] != 0)) phenocov_mvmr(pcor, S) else 0
  Fc <- if (!is.null(fm)) tryCatch(quiet(strength_mvmr(fm, gencov = gc)), error = function(e) NULL) else NULL
  Qa <- if (!is.null(fm)) tryCatch(quiet(pleiotropy_mvmr(fm, gencov = gc)), error = function(e) NULL) else NULL
  list(ok = TRUE, nsnp = nrow(d), b = cf[, 1], se = se, p = 2 * pnorm(-abs(cf[, 1] / se)),
       condF = if (!is.null(Fc)) as.numeric(Fc[1, ]) else rep(NA_real_, k + 1),
       Q = if (!is.null(Qa)) Qa$Qstat else NA_real_, Q_p = if (!is.null(Qa)) Qa$Qpval else NA_real_)
}

source(file.path(PKG, "07b_serial.R"))   # serial (chain) mediation: serial_pair()
for (pr in PAIRS) {
EXPO <- pr[1]; OUTC <- pr[2]
cat(sprintf("\n===== %s -> M -> %s =====\n", EXPO, OUTC))
A <- mr[exposure == EXPO & analysis %like% "^A_" & p < MED_P, .(M = outcome, fam = sub("A_trait_to_", "", analysis), pA = p, rA = robust)]
B <- mr[outcome == OUTC & analysis %like% "^B_" & p < MED_P, .(M = exposure, pB = p, rB = robust)]
AB <- merge(A, B, by = "M")
AB <- merge(AB, cl[, .(M = metabolite, cluster)], by = "M", all.x = TRUE)
AB[fam == "metabolite", n_cluster_pass := .N, by = cluster]
AB[fam == "metabolite" & is.na(cluster), cluster := paste0("unclustered_", M)]
met <- AB[fam == "metabolite"][order(pmax(pA, pB))][!duplicated(cluster)]           # one metabolite per cluster
cand <- rbind(AB[fam == "protein"], met, data.table(M = setdiff(INDEP_TRAITS, c(EXPO, OUTC)), fam = "trait"), fill = TRUE)
iE <- rd(id, "trait", paste0(EXPO, ".rds")); xE <- rd(xd, "trait", paste0(EXPO, ".rds")); xY <- rd(xd, "trait", paste0(OUTC, ".rds"))
if (is.null(iE) || nrow(iE) < 2 || is.null(xY)) { cat("no usable instruments for", EXPO, "- skipped\n"); next }
# protein modules: candidate if X -> module and module -> Y both p < MED_P
pmc <- rbindlist(lapply(unique(PMOD$cluster), function(mod) {
  g <- get_module(mod); if (is.null(g) || !nrow(g$i)) return(NULL)
  a_ <- uni(iE, g$x)
  # module -> Y with the same sensitivity analyses as single-protein MR (run_pair: per-SNP Steiger, outcome-GWS removal)
  rb <- run_pair(g$i, xY[SNP %in% g$i$SNP], "module", OUTC, "module")
  h <- merge(harmonise(g$i, xY[SNP %in% g$i$SNP]), g$i[, .(SNP, owner)], by = "SNP")
  # leave-one-member-out: drop each contributing member's SNPs in turn; the worst p says whether one member carries it
  ow <- unique(h$owner); lo <- if (length(ow) >= 2) vapply(ow, function(o) ivw_sub(h[owner != o])$p, 1) else setNames(NA_real_, ow[1])
  drv <- if (length(ow) >= 2) names(which.max(lo)) else ow[1]
  pno <- if (nrow(h) >= 3) rb$p_nogws else NA_real_
  # Q_p of module -> Y: low = members' cis-pQTLs disagree (members do not share one effect on Y)
  data.table(M = mod, fam = "protein_module", cluster = mod, source = PMOD[cluster == mod, source[1]], pA = a_$p, pB = rb$p,
             a = a_$b, b = rb$b, Q_p_M_to_Y = rb$Q_p, n_inst = nrow(h), members_instrumenting = length(ow),
             n_outcome_gws = sum(h$py < GWS_P), pB_steiger = rb$p_steiger, pB_nogws = pno,
             pB_leave1member_max = max(lo), driver = drv,
             instr_key = paste(sort(h$SNP), collapse = ","), members = g$members)
}))
if (nrow(pmc)) {
  pmc[, `:=`(fdrA = p.adjust(pA, "BH"), fdrB = p.adjust(pB, "BH"))]   # many overlapping modules: see FDR too
  # modules with identical instrument sets (e.g. five Reactome pathways sharing only FURIN's cis-pQTL) are one test on
  # the Y side: keep the one with the best A leg, point the others to it
  pmc <- pmc[order(pA)][, dup_of := fifelse(seq_len(.N) == 1L | instr_key == "", "", M[1]), by = instr_key]
  # module-level evidence needs >= 2 members contributing instruments, >= 3 loci, and module -> Y that survives the
  # per-SNP Steiger filter, removing outcome-GWS SNPs, and leaving out any single member. Otherwise the signal belongs
  # to one protein (driver): report it as single-protein MR/coloc, not as a module.
  pmc[, module_ok := members_instrumenting >= 2 & n_inst >= 3 & dup_of == "" &
        !is.na(pB_steiger) & pB_steiger < MED_P & !is.na(pB_nogws) & pB_nogws < MED_P &
        !is.na(pB_leave1member_max) & pB_leave1member_max < MED_P]
  pmc[, note := fifelse(module_ok, "",
          fifelse(dup_of != "", paste0("same_instruments_as:", dup_of),
          fifelse(members_instrumenting < 2 | n_inst < 3, paste0("single_member_or_few_loci(driver:", driver, ")"),
          fifelse(is.na(pB_nogws) | pB_nogws >= MED_P, paste0("outcome_GWS_driven(driver:", driver, ")"),
          fifelse(is.na(pB_steiger) | pB_steiger >= MED_P, "steiger_fails",
                  paste0("one_member_carries_it(driver:", driver, ")"))))))]
  pmc[, instr_key := NULL]
  fwrite(pmc, file.path(od, sprintf("protein_modules_%s_to_%s.tsv", EXPO, OUTC)), sep = "\t")
  cat("protein modules: tested", nrow(pmc), "| pA & pB <", MED_P, ":", pmc[pA < MED_P & pB < MED_P, .N],
      "| module-level (module_ok):", pmc[module_ok & pA < MED_P, .N], "\n")
  cand <- rbind(cand, pmc[module_ok & pA < MED_P & pB < MED_P, .(M, fam, cluster, pA, pB)], fill = TRUE)
}
cat(nrow(cand), "candidate mediators (", paste(cand[, .N, by = fam][, paste(fam, N)], collapse = ", "), "); metabolites passing:",
    AB[fam == "metabolite", .N], "in", nrow(met), "clusters; protein modules tested:", nrow(pmc), "\n")
tot <- uni(iE, xY)
res <- list(); IM <- list(); XM <- list(); AX <- list()
for (k in seq_len(nrow(cand))) {
  m <- cand$M[k]; f <- cand$fam[k]
  if (f == "protein_module") { g <- get_module(m); iM <- g$i; xM <- g$x } else { iM <- rd(id, f, paste0(m, ".rds")); xM <- rd(xd, f, paste0(m, ".rds")) }
  if (is.null(iM) || !nrow(iM) || is.null(xM)) next
  IM[[m]] <- iM; XM[[m]] <- xM
  a_ <- uni(iE, xM); AX[[m]] <- a_
  base <- data.table(exposure = EXPO, outcome = OUTC, mediator = m, family = f, cluster = cand$cluster[k],
                     n_cluster_pass = cand$n_cluster_pass[k], MR_X_to_M_robust = cand$rA[k], MR_M_to_Y_robust = cand$rB[k])
  ft <- fit_mvmr(iE, xE, xY, list(iM), list(xM))
  if (!ft$ok) { res[[length(res) + 1]] <- cbind(base, nsnp_mvmr = ft$nsnp, note = "too few SNPs"); next }
  b_ <- ft$b[2]; sb <- ft$se[2]; ind <- a_$b * b_; sind <- sqrt(a_$b^2 * sb^2 + b_^2 * a_$se^2)
  res[[length(res) + 1]] <- cbind(base, data.table(
    nsnp_mvmr = ft$nsnp, a_X_to_M = a_$b, a_se = a_$se, a_p = a_$p, a_nsnp = a_$nsnp,
    b_M_to_Y_adj = b_, b_se = sb, b_p = ft$p[2], direct_X = ft$b[1], direct_se = ft$se[1], direct_p = ft$p[1],
    total_X = tot$b, total_se = tot$se, total_p = tot$p,
    indirect = ind, indirect_se = sind, indirect_p = 2 * pnorm(-abs(ind / sind)),
    prop_mediated = ind / tot$b, diff_method = tot$b - ft$b[1],
    condF_X = ft$condF[1], condF_M = ft$condF[2], Q_mvmr = ft$Q, Q_mvmr_p = ft$Q_p, note = ""))
}
out <- rbindlist(res, fill = TRUE)
if (nrow(out) && "indirect_p" %in% names(out)) {
  out[, indirect_fdr := p.adjust(indirect_p, "BH")]
  out[, note := trimws(paste(note, fifelse(!is.na(condF_M) & condF_M < MIN_F, "weak_conditional_F(M collinear with X instruments)", ""),
                              fifelse(!is.na(Q_mvmr_p) & Q_mvmr_p < 0.05, "mvmr_heterogeneity", "")))]
  out <- out[order(indirect_p)]
}
fwrite(out, file.path(od, sprintf("mvmr_%s_to_%s.tsv", EXPO, OUTC)), sep = "\t")
cat(sprintf("total %s -> %s: b = %.3f (se %.3f, p %.1e, %d SNPs)\n", EXPO, OUTC, tot$b, tot$se, tot$p, tot$nsnp))
if (nrow(out) && "indirect_p" %in% names(out)) print(head(out[, .(mediator, family, cluster, nsnp_mvmr, a_X_to_M, b_M_to_Y_adj, indirect, indirect_p, prop_mediated, condF_M)], 15))

# joint MVMR: X together with a set of mediators, built greedily: candidates (single-MVMR indirect p < 0.05; all other
# traits) are added strongest first and kept only if every mediator in the model still has conditional F >= JOINT_MIN_F
# (collinear mediators make the joint estimates unstable). Mediated share two ways:
#   difference: 1 - direct / total;   product: sum_k a_k * b_k / total (a_k = X -> M_k univariable, b_k = joint M_k effect;
#   SE by the delta method ignoring covariances between terms). The product method is less affected by a weakly
#   instrumented direct effect of X (low condF_X), the difference method by mediator-mediator paths.
J <- list()
safe_fit <- function(ms) tryCatch(fit_mvmr(iE, xE, xY, IM[ms], XM[ms]), error = function(e) list(ok = FALSE, nsnp = NA))
greedy <- function(cands) {
  kept <- character(); ft <- NULL; rej <- character()
  for (m in cands) {
    if (length(kept) >= JOINT_MAX) break
    f <- safe_fit(c(kept, m))
    mf <- if (isTRUE(f$ok)) suppressWarnings(min(f$condF[-1])) else NA
    if (isTRUE(f$ok) && !is.na(mf) && mf >= JOINT_MIN_F) { kept <- c(kept, m); ft <- f }
    else rej <- c(rej, sprintf("%s(F=%s)", m, if (is.na(mf)) "NA" else round(mf, 1)))
  }
  list(ms = kept, ft = ft, rejected = paste(rej, collapse = " "))
}
if (nrow(out) && "indirect_p" %in% names(out)) {
  ord <- out[!is.na(indirect_p) & mediator %in% names(IM)][order(indirect_p)]
  sets <- list(traits = ord[family == "trait", mediator],
               proteins = ord[family == "protein" & indirect_p < 0.05, mediator],
               protein_modules = ord[family == "protein_module" & indirect_p < 0.05, mediator],
               metabolites = ord[family == "metabolite" & indirect_p < 0.05, mediator])
  if (sum(lengths(sets) > 0) >= 2) sets[["all"]] <- ord[mediator %in% unlist(sets), mediator]
  for (sn in names(sets)) {
    if (!length(sets[[sn]])) next
    g <- greedy(sets[[sn]]); ms <- g$ms; ft <- g$ft
    if (!length(ms)) { J[[length(J) + 1]] <- data.table(exposure = EXPO, outcome = OUTC, model = sn, term = NA, role = "none",
                                                         note = "no mediator with conditional F >= JOINT_MIN_F", rejected = g$rejected); next }
    dse <- sqrt(tot$se^2 + ft$se[1]^2)   # approximate SE of total - direct (treats them as independent: conservative)
    av <- vapply(ms, function(m) AX[[m]]$b, 1); asv <- vapply(ms, function(m) AX[[m]]$se, 1); bv <- ft$b[-1]; bsv <- ft$se[-1]
    ind <- sum(av * bv); ise <- sqrt(sum(av^2 * bsv^2 + bv^2 * asv^2))
    J[[length(J) + 1]] <- data.table(exposure = EXPO, outcome = OUTC, model = sn, term = c(EXPO, ms), role = c("direct", rep("mediator", length(ms))),
      family = c("exposure", out[match(ms, mediator), family]), cluster = c(NA, out[match(ms, mediator), cluster]),
      nsnp_mvmr = ft$nsnp, b = ft$b, se = ft$se, p = ft$p, condF = ft$condF, a_X_to_M = c(NA, av), a_se = c(NA, asv),
      total_X = tot$b, total_se = tot$se, total_p = tot$p,
      mediated = tot$b - ft$b[1], mediated_se = dse, mediated_p = 2 * pnorm(-abs((tot$b - ft$b[1]) / dse)),
      prop_mediated_joint = 1 - ft$b[1] / tot$b,
      indirect_product = ind, indirect_product_se = ise, indirect_product_p = 2 * pnorm(-abs(ind / ise)), prop_mediated_product = ind / tot$b,
      Q_mvmr = ft$Q, Q_mvmr_p = ft$Q_p, note = fifelse(!is.na(ft$condF) & ft$condF < MIN_F, "weak_conditional_F", ""), rejected = g$rejected)
  }
}
J <- rbindlist(J, fill = TRUE)
fwrite(J, file.path(od, sprintf("mvmr_joint_%s_to_%s.tsv", EXPO, OUTC)), sep = "\t")
if (nrow(J) && "prop_mediated_joint" %in% names(J)) {
  cat("joint MVMR (direct effect of", EXPO, "with all mediators of a set in one model):\n")
  nm <- J[role == "mediator", .(n_med = .N, mediators = paste(term, collapse = " ")), by = model]
  print(merge(J[role == "direct"], nm, by = "model")[, .(model, n_med, nsnp_mvmr, direct = b, direct_p = p, condF_X = condF, total_X,
        prop_diff = prop_mediated_joint, prop_product = prop_mediated_product, product_p = indirect_product_p, mediators)])
}
tryCatch(serial_pair(EXPO, OUTC, iE, xE, xY, tot, if (exists("pmc") && is.data.table(pmc)) pmc else data.table()),
         error = function(e) cat("serial mediation failed for", EXPO, "->", OUTC, ":", conditionMessage(e), "\n"))
}
