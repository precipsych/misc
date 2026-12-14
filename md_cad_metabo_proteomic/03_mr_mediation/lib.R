# Shared functions: readers (one per file format), clumping, reference allele frequencies,
# fast allele harmonisation and MR estimators (vectorised; used for ~10^5 exposure-outcome pairs).
suppressMessages(library(data.table))
STD_COLS <- c("SNP", "CHR", "POS", "EA", "OA", "BETA", "SE", "P", "N", "EAF")

finish <- function(d, label) {
  # fread keeps a column as text if any value is out of double range (e.g. P = 1e-400): force numeric.
  # as.numeric("1e-400") underflows to 0, which is fine for thresholds (Steiger uses pmax(P, 1e-300)).
  for (cc in c("BETA", "SE", "P", "N", "EAF")) if (!is.numeric(d[[cc]])) set(d, j = cc, value = suppressWarnings(as.numeric(d[[cc]])))
  d[, `:=`(EA = toupper(EA), OA = toupper(OA))]
  d <- d[!is.na(BETA) & !is.na(SE) & SE > 0 & !is.na(P) & nzchar(SNP)]
  d <- d[!duplicated(SNP)]
  attr(d, "label") <- label
  d[]
}

# Traits (*.STD): SNP CHR BP PVAL A1 A2 N Z BETA SE FRQ ; A1 = effect allele, FRQ = A1 frequency
read_trait <- function(trait, file = NULL, nrows = Inf) {
  f <- if (is.null(file)) file.path(TRAIT_DIR, sprintf(TRAIT_PATTERN, trait)) else file
  hdr <- names(fread(f, nrows = 0))
  need <- c("SNP", "CHR", "BP", "PVAL", "A1", "A2", "N", "BETA", "SE")
  if (length(miss <- setdiff(need, hdr))) stop("missing columns in ", f, ": ", paste(miss, collapse = " "))
  d <- fread(f, select = intersect(c(need, "FRQ"), hdr), nrows = nrows, showProgress = FALSE)
  if (!"FRQ" %in% names(d)) d[, FRQ := NA_real_]          # no allele frequency: filled from 1000G EUR where needed
  setnames(d, c("BP", "PVAL", "A1", "A2", "FRQ"), c("POS", "P", "EA", "OA", "EAF"))
  if (trait %in% BINARY_TRAITS) {                       # safeguard: odds ratios instead of log(OR)?
    b <- d$BETA[is.finite(d$BETA)]
    if (length(b) > 100 && min(b) > 0 && abs(median(b) - 1) < 0.1) {
      message(trait, ": BETA looks like an odds ratio -> converted to log(OR)"); d[, BETA := log(BETA)]
    }
  }
  setcolorder(d, STD_COLS); finish(d, trait)
}
# Metabolites: CHR POS RSID EffectAllele OtherAllele B SE Z P N Direction  (no allele frequency)
read_metab <- function(name, file = NULL, nrows = Inf) {
  f <- if (is.null(file)) file.path(METAB_DIR, sprintf(METAB_PATTERN, name)) else file
  d <- fread(f, select = c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "P", "N"), nrows = nrows, showProgress = FALSE)
  setnames(d, c("RSID", "EffectAllele", "OtherAllele", "B"), c("SNP", "EA", "OA", "BETA"))
  d[, EAF := NA_real_]; setcolorder(d, STD_COLS); finish(d, name)
}
# Proteins (UKB-PPP, GRCh37, MHC removed): CHR POS RSID EffectAllele OtherAllele B SE Z P N EAF
read_protein <- function(file, label = basename(file), nrows = Inf) {
  d <- fread(file, select = c("CHR", "POS", "RSID", "EffectAllele", "OtherAllele", "B", "SE", "P", "N", "EAF"), nrows = nrows, showProgress = FALSE)
  setnames(d, c("RSID", "EffectAllele", "OtherAllele", "B"), c("SNP", "EA", "OA", "BETA"))
  setcolorder(d, STD_COLS); finish(d, label)
}
read_any <- function(family, name, file) switch(family, trait = read_trait(name, file),
                                                metabolite = read_metab(name, file), protein = read_protein(file, name))

# ---- LD clumping against the 1000G EUR reference (plink 1.9) ----
clump <- function(d, p1, r2, kb) {
  d <- d[P < p1]
  if (!nrow(d)) return(d)
  if (nrow(d) == 1) return(d)
  tf <- tempfile(); on.exit(unlink(paste0(tf, c("", ".clumped", ".log", ".nosex"))), add = TRUE)
  fwrite(d[, .(SNP, P)], tf, sep = "\t")
  st <- system2(PLINK, c("--bfile", REF_BFILE, "--memory", PLINK_MEM, "--threads", 1, "--clump", tf, "--clump-p1", p1, "--clump-p2", 1, "--clump-r2", r2,
                         "--clump-kb", kb, "--out", tf, "--silent"), stdout = FALSE, stderr = FALSE)
  lg <- if (file.exists(paste0(tf, ".log"))) paste(readLines(paste0(tf, ".log")), collapse = " ") else ""
  if (!identical(as.integer(st), 0L) && !grepl("No valid|No significant", lg))
    stop("plink --clump failed (exit ", st, "); is plink on PATH and REF_BFILE correct? ", substr(lg, nchar(lg) - 300, nchar(lg)))
  cf <- paste0(tf, ".clumped")
  if (!file.exists(cf)) {                       # none of the SNPs in the reference: keep the single top SNP
    return(d[order(P)][1])
  }
  keep <- fread(cf)$SNP
  d[SNP %in% keep]
}

# ---- reference allele frequencies (A1 frequency from 1000G EUR) for a set of SNPs ----
ref_freq <- function(snps) {
  tf <- tempfile(); on.exit(unlink(paste0(tf, c("", ".frq", ".log", ".nosex"))), add = TRUE)
  writeLines(unique(snps), tf)
  st <- system2(PLINK, c("--bfile", REF_BFILE, "--memory", PLINK_MEM, "--threads", 1, "--extract", tf, "--freq", "--out", tf, "--silent"), stdout = FALSE, stderr = FALSE)
  if (!identical(as.integer(st), 0L) && !file.exists(paste0(tf, ".log"))) stop("plink --freq failed; is plink on PATH?")
  if (!file.exists(paste0(tf, ".frq"))) return(data.table(SNP = character(), RA1 = character(), RA2 = character(), RMAF = numeric()))
  f <- fread(paste0(tf, ".frq"))[, .(SNP, RA1 = A1, RA2 = A2, RMAF = MAF)]
  f[!duplicated(SNP)]
}
# ---- LD proxies (1000G EUR) for SNPs that an outcome file lacks ----
# returns SNP (target), proxy, r2, dist, t1/p1 and t2/p2 = in-phase allele pairs (target allele, proxy allele).
# Only SNVs; palindromic proxies are dropped (strand cannot be resolved without frequencies).
ld_proxies <- function(snps, r2 = PROXY_R2, kb = PROXY_KB) {
  empty <- data.table(SNP = character(), pos = integer(), proxy = character(), r2 = numeric(), dist = integer(), t1 = character(), p1 = character(), t2 = character(), p2 = character())
  if (!length(snps)) return(empty)
  tf <- tempfile(); on.exit(unlink(paste0(tf, c("", ".ld", ".log", ".nosex"))), add = TRUE)
  writeLines(unique(snps), tf)
  ld <- rbindlist(lapply(1:22, function(chr) {           # one chromosome at a time: bounded memory and output
    unlink(paste0(tf, ".ld"))
    st <- system2(PLINK, c("--bfile", REF_BFILE, "--memory", PLINK_MEM, "--threads", 1, "--chr", chr, "--r2", "in-phase",
                           "--ld-snp-list", tf, "--ld-window-kb", kb, "--ld-window", 999999, "--ld-window-r2", r2, "--out", tf, "--silent"),
                  stdout = FALSE, stderr = FALSE)
    if (!file.exists(paste0(tf, ".ld"))) {
      lg <- if (file.exists(paste0(tf, ".log"))) paste(readLines(paste0(tf, ".log")), collapse = " ") else ""
      if (!identical(as.integer(st), 0L) && !grepl("no valid variants|(no|0) variants|all variants|variants excluded", lg, ignore.case = TRUE))
        stop("plink --r2 failed on chr ", chr, " (exit ", st, if (identical(as.integer(st), 137L)) ": killed, out of memory" else "", ") ",
             substr(lg, max(1, nchar(lg) - 300), nchar(lg)))
      return(NULL)
    }
    x <- fread(paste0(tf, ".ld"), colClasses = list(character = "PHASE"))
    x[SNP_A != SNP_B & grepl("^[ACGT]{2}/[ACGT]{2}$", PHASE), .(SNP_A, BP_A, SNP_B, BP_B, R2, PHASE)]
  }), fill = TRUE)
  if (!nrow(ld)) return(empty)
  ld <- ld[SNP_A != SNP_B & grepl("^[ACGT]{2}/[ACGT]{2}$", PHASE)]
  ld[, `:=`(t1 = substr(PHASE, 1, 1), p1 = substr(PHASE, 2, 2), t2 = substr(PHASE, 4, 4), p2 = substr(PHASE, 5, 5))]
  ld <- ld[!is_pal(p1, p2) & t1 != t2 & p1 != p2]
  ld[, .(SNP = SNP_A, pos = BP_A, proxy = SNP_B, r2 = R2, dist = abs(BP_B - BP_A), t1, p1, t2, p2)]
}
# add rows for union SNPs missing from d, taken from their best LD proxy present in d (alleles translated to the target)
with_proxies <- function(d, U, px) {
  x <- d[SNP %in% U]; x[, `:=`(proxy_snp = NA_character_, proxy_r2 = NA_real_)]
  miss <- setdiff(U, d$SNP)
  if (is.null(px) || !length(miss)) return(x)
  cand <- px[SNP %in% miss & proxy %in% d$SNP]
  if (!nrow(cand)) return(x)
  setorder(cand, SNP, -r2, dist); cand <- cand[!duplicated(SNP)]
  pr <- d[match(cand$proxy, d$SNP)]
  e <- pr$EA; o <- pr$OA
  off <- !((e == cand$p1 & o == cand$p2) | (e == cand$p2 & o == cand$p1))       # outcome on the other strand than 1000G?
  e[off] <- comp[e[off]]; o[off] <- comp[o[off]]
  ea <- fifelse(e == cand$p1 & o == cand$p2, cand$t1, fifelse(e == cand$p2 & o == cand$p1, cand$t2, NA_character_))
  oa <- fifelse(ea == cand$t1, cand$t2, cand$t1)
  add <- data.table(SNP = cand$SNP, CHR = pr$CHR, POS = as.integer(cand$pos), EA = ea, OA = oa, BETA = pr$BETA, SE = pr$SE, P = pr$P, N = pr$N,
                    EAF = NA_real_, proxy_snp = cand$proxy, proxy_r2 = cand$r2)
  rbind(x, add[!is.na(EA)], fill = TRUE)
}

# fill missing EAF (effect-allele frequency) from the reference, aligned to EA
fill_eaf <- function(d, rf) {
  if (!anyNA(d$EAF)) return(d)
  m <- rf[d, on = "SNP"]
  e <- fifelse(m$EA == m$RA1, m$RMAF, fifelse(m$EA == m$RA2, 1 - m$RMAF, NA_real_))
  d[is.na(EAF), EAF := e[is.na(d$EAF)]]
  d
}

# ---- harmonisation: align outcome to exposure effect allele ----
comp <- c(A = "T", T = "A", C = "G", G = "C")
is_pal <- function(a, b) (a == "A" & b == "T") | (a == "T" & b == "A") | (a == "C" & b == "G") | (a == "G" & b == "C")
harmonise <- function(x, y, pal_window = 0.08) {
  # x, y: data.tables with SNP EA OA BETA SE P N EAF ; returns merged aligned table
  m <- merge(x[, .(SNP, CHR, POS, ea = EA, oa = OA, bx = BETA, sx = SE, px = P, nx = N, fx = EAF)],
             y[, .(SNP, EA, OA, by = BETA, sy = SE, py = P, ny = N, fy = EAF)], by = "SNP")
  if (!nrow(m)) return(m)
  same <- m$EA == m$ea & m$OA == m$oa
  swap <- m$EA == m$oa & m$OA == m$ea
  cEA <- comp[m$EA]; cOA <- comp[m$OA]
  csame <- !same & !swap & cEA == m$ea & cOA == m$oa
  cswap <- !same & !swap & cEA == m$oa & cOA == m$ea
  flip <- swap | cswap
  m[flip, `:=`(by = -by, fy = 1 - fy)]
  m <- m[same | swap | csame | cswap]
  pal <- is_pal(m$ea, m$oa)
  if (any(pal)) {                              # palindromic: keep only if frequencies resolve the strand
    fx <- m$fx; fy <- m$fy
    ok <- !is.na(fx) & !is.na(fy) & abs(fx - 0.5) > pal_window & abs(fy - 0.5) > pal_window
    wrong <- ok & (fx - 0.5) * (fy - 0.5) < 0
    m[pal & wrong, `:=`(by = -by, fy = 1 - fy)]
    m <- m[!pal | ok]
  }
  m
}

# ---- MR estimators ----
mr_all <- function(bx, sx, by, sy, nboot = 200) {
  n <- length(bx)
  out <- list(nsnp = n, method = NA_character_, b = NA_real_, se = NA_real_, p = NA_real_,
              Q = NA_real_, Q_p = NA_real_, egger_b = NA_real_, egger_se = NA_real_, egger_p = NA_real_,
              egger_int = NA_real_, egger_int_p = NA_real_, wm_b = NA_real_, wm_se = NA_real_, wm_p = NA_real_,
              F_mean = mean((bx / sx)^2))
  if (n == 0) return(out)
  if (n == 1) {
    out$method <- "Wald ratio"; out$b <- by / bx; out$se <- sy / abs(bx)
    out$p <- 2 * pnorm(-abs(out$b / out$se)); return(out)
  }
  w <- 1 / sy^2
  b <- sum(w * bx * by) / sum(w * bx^2)
  se_f <- sqrt(1 / sum(w * bx^2))
  Q <- sum(w * (by - b * bx)^2); phi <- Q / (n - 1)
  se <- se_f * max(1, sqrt(phi))
  out$method <- "IVW (MRE)"; out$b <- b; out$se <- se
  out$p <- if (n > 2) 2 * pt(-abs(b / se), n - 1) else 2 * pnorm(-abs(b / se))
  out$Q <- Q; out$Q_p <- pchisq(Q, n - 1, lower.tail = FALSE)
  if (n >= 3) {
    s <- sign(bx); bxo <- abs(bx); byo <- by * s
    fit <- lm(byo ~ bxo, weights = 1 / sy^2)
    cf <- summary(fit)$coefficients; sig <- max(1, summary(fit)$sigma)
    se_s <- cf[, 2] / summary(fit)$sigma * sig
    out$egger_b <- cf[2, 1]; out$egger_se <- se_s[2]; out$egger_p <- 2 * pt(-abs(cf[2, 1] / se_s[2]), n - 2)
    out$egger_int <- cf[1, 1]; out$egger_int_p <- 2 * pt(-abs(cf[1, 1] / se_s[1]), n - 2)
    wmed <- function(bi, si) {
      o <- order(bi); bi <- bi[o]; wi <- (1 / si[o]^2); wi <- wi / sum(wi)
      cw <- cumsum(wi) - 0.5 * wi; j <- max(which(cw < 0.5))
      if (!is.finite(j) || j >= length(bi)) return(bi[length(bi)])
      bi[j] + (bi[j + 1] - bi[j]) * (0.5 - cw[j]) / (cw[j + 1] - cw[j])
    }
    biv <- by / bx; siv <- sy / abs(bx)
    out$wm_b <- wmed(biv, siv)
    if (nboot > 1) {
      bs <- replicate(nboot, { bxb <- rnorm(n, bx, sx); byb <- rnorm(n, by, sy); wmed(byb / bxb, sy / abs(bxb)) })
      out$wm_se <- sd(bs); out$wm_p <- 2 * pnorm(-abs(out$wm_b / out$wm_se))
    }
  }
  out
}
# Steiger directionality from p-values and N (r^2 approximated from z^2 / (z^2 + N))
# variance explained per SNP: quantitative traits z2/(z2+N); binary traits (BETA = log-OR) on the latent logistic scale
#   r2 = v / (v + pi^2/3), v = b^2 * 2f(1-f)  (as TwoSampleMR get_r_from_lor, without prevalence); falls back to z2/(z2+N)
#   when the allele frequency is missing. The observed-scale z2/N understates r2 for case-control GWAS.
snp_r2 <- function(b, se, n, f, binary) {
  z2 <- (b / se)^2; r <- z2 / (z2 + n)
  if (binary) { v <- b^2 * 2 * f * (1 - f); rl <- v / (v + pi^2 / 3); r <- fifelse(is.na(rl), r, rl) }
  r
}
# per-SNP Steiger test (Fisher z of the two correlations); one-sided: z < qnorm(p) means the SNP explains significantly
# more variance in the outcome than in the exposure. A plain rx > ry rule drops SNPs on outcome noise when per-SNP
# exposure r2 is tiny (e.g. MD, r2 ~ 7e-5, against a 34k protein GWAS: |z_out| > 1.5 suffices) and biases the
# filtered estimate to the null; the test removes only SNPs that are significantly stronger for the outcome.
steiger_snp_reverse <- function(rx, ry, nx, ny, p = STEIGER_SNP_P) {
  z <- (atanh(sqrt(rx)) - atanh(sqrt(ry))) / sqrt(1 / (nx - 3) + 1 / (ny - 3))
  !is.na(z) & z < qnorm(p)
}
steiger <- function(r2x_snp, r2y_snp, nx, ny) {
  r2x <- sum(r2x_snp); r2y <- sum(r2y_snp)
  rx <- sqrt(r2x); ry <- sqrt(r2y); nxm <- mean(nx); nym <- mean(ny)
  z <- (atanh(rx) - atanh(ry)) / sqrt(1 / (nxm - 3) + 1 / (nym - 3))
  list(steiger_r2_exp = r2x, steiger_r2_out = r2y, steiger_dir = r2x > r2y, steiger_p = 2 * pnorm(-abs(z)))
}
# IVW (or Wald ratio) on a subset of harmonised SNPs
ivw_sub <- function(h) { if (!nrow(h)) return(list(n = 0L, b = NA_real_, se = NA_real_, p = NA_real_))
  r <- mr_all(h$bx, h$sx, h$by, h$sy, nboot = 0); list(n = r$nsnp, b = r$b, se = r$se, p = r$p) }
run_pair <- function(x, y, exposure, outcome, analysis) {
  h <- harmonise(x, y)
  r <- mr_all(h$bx, h$sx, h$by, h$sy)
  rx <- snp_r2(h$bx, h$sx, h$nx, h$fx, exposure %in% BINARY_TRAITS); ry <- snp_r2(h$by, h$sy, h$ny, h$fy, outcome %in% BINARY_TRAITS)
  st <- if (nrow(h)) steiger(rx, ry, h$nx, h$ny) else list(steiger_r2_exp = NA, steiger_r2_out = NA, steiger_dir = NA, steiger_p = NA)
  np <- if ("proxy_snp" %in% names(y)) sum(h$SNP %in% y$SNP[!is.na(y$proxy_snp)]) else 0L
  # pleiotropy sensitivity: (1) per-SNP Steiger filter: drop SNPs explaining significantly more variance in the outcome
  #                             than in the exposure (one-sided per-SNP Steiger p < STEIGER_SNP_P)
  #                         (2) drop SNPs associated with the outcome at genome-wide significance (only with >= 3 SNPs)
  s1 <- s2 <- list(n = 0L, b = NA_real_, se = NA_real_, p = NA_real_)
  if (nrow(h)) {
    srev <- steiger_snp_reverse(rx, ry, h$nx, h$ny)
    s1 <- ivw_sub(h[!is.na(rx) & !is.na(ry) & !srev])
    if (nrow(h) >= 3) s2 <- ivw_sub(h[py >= GWS_P])
  }
  c(list(analysis = analysis, exposure = exposure, outcome = outcome, snps = paste(head(h$SNP, 20), collapse = ";"), n_proxy = np), r, st,
    list(n_steiger_rev = if (nrow(h)) sum(srev) else 0L, n_steiger = s1$n, b_steiger = s1$b, se_steiger = s1$se, p_steiger = s1$p,
         n_nogws = s2$n, b_nogws = s2$b, se_nogws = s2$se, p_nogws = s2$p))
}
# clusters of correlated entities from the correlation of z-scores over the union SNPs (directly genotyped rows only,
# no proxies). For UKB measures the z-correlation over mostly-null SNPs approximates the phenotypic correlation (shared
# sample) plus shared genetic effects. Average-linkage clustering on 1 - |r|, cut at |r| >= r_cut. sign = direction of
# each member relative to the cluster representative (used to build protein module scores).
entity_clusters <- function(X, r_cut, prefix = "M") {
  if (length(X) < 2) return(data.table(metabolite = names(X), cluster = paste0(prefix, "01_", names(X)), rep = names(X), n_members = 1L, mean_abs_r = 1, sign = 1))
  ref <- X[[1]]; if ("proxy_snp" %in% names(ref)) ref <- ref[is.na(proxy_snp)]
  ref <- ref[!duplicated(SNP), .(SNP, EA0 = EA, OA0 = OA)]
  Z <- sapply(X, function(d) {
    d <- d[!duplicated(SNP)][ref, on = "SNP"]; s <- fifelse(d$EA == d$EA0, 1, fifelse(d$EA == d$OA0, -1, NA_real_))
    if ("proxy_snp" %in% names(d)) s[!is.na(d$proxy_snp)] <- NA
    s * d$BETA / d$SE })
  Z <- Z[rowSums(is.na(Z)) == 0, , drop = FALSE]
  r <- cor(Z); r[is.na(r)] <- 0
  k <- cutree(hclust(as.dist(1 - abs(r)), "average"), h = 1 - r_cut)
  out <- rbindlist(lapply(split(names(k), k), function(m) {
    rr <- abs(r[m, m, drop = FALSE]); rep <- m[which.max(colMeans(rr))]
    data.table(metabolite = m, rep = rep, n_members = length(m), mean_abs_r = round(colMeans(rr), 3), sign = sign(r[rep, m]) + (r[rep, m] == 0))
  }))
  ord <- out[, .N, by = rep][order(-N, rep)][, cluster := sprintf("%s%02d_%s", prefix, .I, rep)]
  out <- merge(out, ord[, .(rep, cluster)], by = "rep"); setcolorder(out, c("metabolite", "cluster", "rep", "n_members", "mean_abs_r", "sign"))
  out <- out[order(cluster, -mean_abs_r)]; setattr(out, "n_snps", nrow(Z)); out
}
metab_clusters <- function(X, r_cut = METAB_CLUSTER_R) entity_clusters(X, r_cut, "M")

# protein module score: sign-aligned mean of the members' per-SNP effects (per SD of the average member).
# Var = w' S R S w with R = correlation of the members' z-scores (their sampling errors are correlated: same UKB-PPP
# sample). At a member's own cis instrument SNP (own: list of instrument SNP ids per member) the score effect is taken
# from that member alone (beta_k / K, SE se_k / K): a cis-pQTL acts on its own protein, and averaging in the other
# members' estimation noise would dilute every cis instrument K-fold. ext: member extracts; sg: member signs.
module_score <- function(ext, sg, own = NULL) {
  K <- length(ext); ref <- ext[[1]][!duplicated(SNP), .(SNP, CHR, POS, EA, OA, EAF)]
  Bm <- Sm <- Nm <- matrix(NA_real_, nrow(ref), K)
  for (j in seq_len(K)) {
    d <- ext[[j]][!duplicated(SNP)][ref, on = "SNP"]
    s <- fifelse(d$EA == ref$EA & d$OA == ref$OA, 1, fifelse(d$EA == ref$OA & d$OA == ref$EA, -1, NA_real_))
    Bm[, j] <- s * d$BETA * sg[j]; Sm[, j] <- d$SE; Nm[, j] <- d$N
  }
  ok <- rowSums(is.na(Bm) | is.na(Sm)) == 0; ref <- ref[ok]; Bm <- Bm[ok, , drop = FALSE]; Sm <- Sm[ok, , drop = FALSE]; Nm <- Nm[ok, , drop = FALSE]
  Z <- Bm / Sm; null <- rowSums(abs(Z) > 4) == 0                       # noise correlation from SNPs without strong effects
  R <- suppressWarnings(cor(Z[null, , drop = FALSE])); R[is.na(R)] <- 0; diag(R) <- 1
  W <- Sm / K; v <- rowSums((W %*% R) * W)
  b <- rowMeans(Bm)
  if (!is.null(own)) {
    O <- sapply(seq_len(K), function(j) ref$SNP %in% own[[j]]); if (!is.matrix(O)) O <- matrix(O, ncol = K)
    cis <- rowSums(O) > 0
    if (any(cis)) {
      Bo <- Bm[cis, , drop = FALSE] * O[cis, , drop = FALSE]; So <- (Sm[cis, , drop = FALSE] / K) * O[cis, , drop = FALSE]
      b[cis] <- rowSums(Bo) / K; v[cis] <- rowSums(So^2)
    }
    ref[, cis_member := if (any(cis)) apply(O, 1, function(o) paste(which(o), collapse = ",")) else ""]
  }
  se <- sqrt(v)
  ref[, `:=`(BETA = b, SE = se, P = 2 * pnorm(-abs(b / se)), N = rowMeans(Nm, na.rm = TRUE))][]
}

# knowledge-based protein modules for the measured assays (step 5): Reactome pathways and STRING communities.
#   Reactome: pathways with min_size..max_size measured proteins; redundancy pruned (most specific first, keep if
#             Jaccard < jac with every kept pathway).
#   STRING:   edges with combined score >= 0.7 among measured proteins; Louvain communities, split again until <= max_size.
# assays: assay names as in the extracts (GENE or GENE__Panel; one assay per gene is used). Returns protein, module, source, description.
knowledge_modules <- function(assays, gmt, string_file, min_size = 3, max_size = 30, jac = 0.5) {
  gene <- sub("__.*", "", assays)
  g2a <- data.table(gene, assay = assays)[order(gene, assay)][!duplicated(gene)]
  measured <- g2a$gene; out <- list()
  if (file.exists(gmt)) {
    L <- strsplit(readLines(gmt), "\t")
    rp <- rbindlist(lapply(L, function(x) data.table(name = x[1], id = x[2], genes = list(intersect(unique(x[-(1:2)]), measured)))))
    rp[, n := lengths(genes)]; rp <- rp[n >= min_size & n <= max_size][order(n, id)]
    kept <- list(); keep <- logical(nrow(rp))
    for (i in seq_len(nrow(rp))) {
      g <- rp$genes[[i]]
      if (!length(kept) || all(vapply(kept, function(k) length(intersect(g, k)) / length(union(g, k)), 1) < jac)) { keep[i] <- TRUE; kept[[length(kept) + 1]] <- g }
    }
    rp <- rp[keep]
    san <- function(s) substr(gsub("_+", "_", gsub("[^A-Za-z0-9]+", "_", s)), 1, 40)
    out$R <- rp[, .(gene = unlist(genes)), by = .(module = paste0("R_", sub("R-HSA-", "", id), "_", san(name)), description = name)][, source := "Reactome"]
  }
  if (file.exists(string_file) && requireNamespace("igraph", quietly = TRUE)) {
    s <- fread(string_file)[gene1 %in% measured & gene2 %in% measured]
    if (nrow(s)) {
      G <- igraph::simplify(igraph::graph_from_data_frame(s[, .(gene1, gene2, weight = score)], directed = FALSE), edge.attr.comb = "max")
      set.seed(1)
      split_comm <- function(g) {
        if (igraph::vcount(g) <= max_size) return(list(igraph::V(g)$name))
        mm <- split(igraph::V(g)$name, igraph::membership(igraph::cluster_louvain(g)))
        if (length(mm) == 1) return(list())
        unlist(lapply(mm, function(m) split_comm(igraph::induced_subgraph(g, m))), recursive = FALSE)
      }
      comps <- split(igraph::V(G)$name, igraph::components(G)$membership)
      cm <- unlist(lapply(comps, function(m) split_comm(igraph::induced_subgraph(G, m))), recursive = FALSE)
      cm <- cm[lengths(cm) >= min_size]
      out$S <- rbindlist(lapply(seq_along(cm), function(i) {
        sg <- igraph::induced_subgraph(G, cm[[i]]); hub <- names(which.max(igraph::strength(sg)))
        data.table(module = sprintf("S%03d_%s", i, hub), gene = cm[[i]], description = paste("STRING community, hub", hub))
      }))[, source := "STRING>=0.70"]
    }
  }
  if (!length(out)) return(data.table(protein = character(), module = character(), source = character(), description = character()))
  merge(rbindlist(out, use.names = TRUE), g2a, by = "gene")[, .(protein = assay, module, source, description)][order(source, module, protein)]
}
