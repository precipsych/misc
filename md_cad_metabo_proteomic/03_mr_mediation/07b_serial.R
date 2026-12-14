# Serial (chain) mediation, sourced by 07_mediation.R; serial_pair() runs once per pair X -> Y.
#
# A chain is an ordered path of nodes ending in Y, e.g.
#   downstream  X -> protein/module -> metabolite -> Y          (MD -> LPL module -> TG-rich lipoproteins -> CAD)
#               X -> protein -> trait -> Y,  X -> trait -> metabolite -> Y,  X -> protein -> metabolite -> trait -> Y
#   upstream    protein/metabolite/trait -> X -> Y,  protein -> metabolite -> X -> (mediator) -> Y
#               (before X only the order protein/module -> metabolite -> X, or one trait -> X)
#               (X as a mediator of an omics effect: answers "what acts through MD", not "how MD acts")
# Every link is a two-sample MR (IVW, run_pair) that must reach p < MED_P. The last node's effect on Y comes from MVMR
# of Y on ALL chain nodes together (its effect not running through the earlier nodes' other paths). Serial effect =
# product of the link effects x that conditional effect; SE, 95% CI and p by Monte Carlo (normal draws per term).
#
# Allowed links (others are not tested):
#   trait -> anything               non-UKB GWAS (BMI, CAD, MD, T2D): clean two-sample
#   protein / module -> trait       cis-pQTL instruments, non-UKB outcome: clean
#   metabolite -> trait             clean
#   protein / module -> metabolite  BOTH UKB: overlapping samples. With overlap the IVW estimate leans toward the
#                                   confounded observational association by up to ~1/F (cis-pQTL F usually > 100, so
#                                   < 1%); kept, flagged (link_kind UKB_overlap, max_overlap_bias = max 1/F), and the
#                                   report adds coloc H4 of the protein's cis region with the metabolite.
#   NOT allowed: metabolite -> protein (genome-wide metabolite instruments include trans-pQTL hotspots, and overlap),
#                protein -> protein, metabolite -> metabolite (overlap and shared-measurement correlation).
#   PhysAct / Sedentary / MVPA / LST (UKB) are never nodes; CAD is never a middle node (its outgoing links are
#   confounded by statin use).
# MVMR with two UKB omics nodes: their SNP-effect errors correlate (same participants). The point estimates of IVW-MVMR
#   do not use that, but conditional F and Q do: gencov = phenotypic correlation (z-score correlation over SNPs with
#   |z| < 2 in both) x se_i x se_j (MVMR::phenocov_mvmr). Non-UKB node pairs get 0 (separate samples).
# Order: for every link the reverse MR is estimated too (for metabolite -> protein only as a check). order_ok = each
#   forward link has p < reverse p or reverse p >= MED_P. MR cannot prove order when both directions are real.
# Nodes considered (pool, per pair): other non-UKB traits; proteins (robust, FDR < MR_SERIAL_POOL_FDR) with X -> P or
#   P -> Y; one metabolite per cluster with X -> M or M -> Y at that FDR; module_ok modules with pA or pB < MED_P;
#   upstream: proteins / metabolites with -> X at that FDR, and proteins with protein -> (that metabolite) at that FDR.
# Chains have at most MR_SERIAL_MAXNODES nodes before Y (default 4, X included); single-mediator chains X -> M -> Y are
#   the standard analysis and are not repeated. Chains are ranked by their weakest link (min |z|) and the best
#   MR_SERIAL_MAX (default 150) per pair are fitted by MVMR (stratified by chain type, see below); BH FDR over the fitted chains.
SER_MAXN <- as.integer(Sys.getenv("MR_SERIAL_MAXNODES", "4"))
SER_MAX <- as.integer(Sys.getenv("MR_SERIAL_MAX", "150"))              # chains fitted per pair
SER_PER_PATTERN <- as.integer(Sys.getenv("MR_SERIAL_PER_PATTERN", "15")) # at most this many per chain type (direction + families)
SER_UP_MAX <- as.integer(Sys.getenv("MR_SERIAL_UP_MAX", "30"))           # at most this many upstream chains
SER_TYPE_MIN <- as.integer(Sys.getenv("MR_SERIAL_PER_TYPE_MIN", "3"))     # the best this many per chain type are fitted first
SER_FDR <- as.numeric(Sys.getenv("MR_SERIAL_POOL_FDR", "0.05"))
SER_DRAWS <- 20000L
UKB_FAM <- c("protein", "protein_module", "metabolite")
NODE <- list(); LINK <- list(); ZC <- list()

get_node <- function(nm, fam) {
  key <- paste(fam, nm)
  if (!is.null(NODE[[key]])) return(if (isFALSE(NODE[[key]])) NULL else NODE[[key]])
  r <- if (fam == "protein_module") { g <- get_module(nm); if (is.null(g)) NULL else list(i = g$i, x = g$x) }
       else list(i = rd(id, fam, paste0(nm, ".rds")), x = rd(xd, fam, paste0(nm, ".rds")))
  if (!is.null(r) && (is.null(r$i) || !nrow(r$i) || is.null(r$x))) r <- NULL
  if (!is.null(r)) r <- c(r, list(name = nm, fam = fam, key = key))
  NODE[[key]] <<- if (is.null(r)) FALSE else r
  r
}
link_ok <- function(fu, fv) fu == "trait" || (fu %in% c("protein", "protein_module") && fv %in% c("trait", "metabolite")) ||
                            (fu == "metabolite" && fv == "trait")
get_link <- function(u, v) {
  key <- paste(u$key, ">", v$key)
  if (!is.null(LINK[[key]])) return(LINK[[key]])
  r <- tryCatch(run_pair(u$i, v$x[SNP %in% u$i$SNP], u$name, v$name, "link"), error = function(e) NULL)
  out <- if (is.null(r) || !is.finite(r$b) || !is.finite(r$se)) list(b = NA_real_, se = NA_real_, p = NA_real_, nsnp = 0L, F = NA_real_, p_steiger = NA_real_, p_nogws = NA_real_)
         else list(b = r$b, se = r$se, p = r$p, nsnp = r$nsnp, F = r$F_mean, p_steiger = r$p_steiger, p_nogws = r$p_nogws)
  LINK[[key]] <<- out; out
}
# z-score correlation of two UKB omics nodes over SNPs null for both (allele-aligned, no proxies) = shared-sample error correlation
zcor <- function(a, b) {
  if (!(a$fam %in% UKB_FAM && b$fam %in% UKB_FAM)) return(0)
  key <- paste(sort(c(a$key, b$key)), collapse = "|"); if (!is.null(ZC[[key]])) return(ZC[[key]])
  pa <- if ("proxy_snp" %in% names(a$x)) a$x[is.na(proxy_snp)] else a$x; pb <- if ("proxy_snp" %in% names(b$x)) b$x[is.na(proxy_snp)] else b$x
  m <- merge(pa[!duplicated(SNP), .(SNP, E1 = toupper(EA), O1 = toupper(OA), za = BETA / SE)],
             pb[!duplicated(SNP), .(SNP, E2 = toupper(EA), O2 = toupper(OA), zb = BETA / SE)], by = "SNP")
  m <- m[(E1 == E2 & O1 == O2) | (E1 == O2 & O1 == E2)][E1 != E2, zb := -zb][abs(za) < 2 & abs(zb) < 2]
  r <- if (nrow(m) >= 100) suppressWarnings(cor(m$za, m$zb)) else 0
  if (!is.finite(r)) r <- 0
  ZC[[key]] <<- r; r
}
mc_prod <- function(b, se) {
  d <- matrix(rnorm(SER_DRAWS * length(b), rep(b, each = SER_DRAWS), rep(se, each = SER_DRAWS)), SER_DRAWS)
  pr <- d[, 1]; for (j in seq_len(ncol(d))[-1]) pr <- pr * d[, j]; s <- sd(pr); est <- prod(b)
  list(est = est, se = s, lo = unname(quantile(pr, 0.025)), hi = unname(quantile(pr, 0.975)), p = 2 * pnorm(-abs(est / s)))
}
one_per_cluster <- function(dt) {   # dt: M, p -> best member per metabolite cluster
  if (!nrow(dt)) return(character())
  dt <- merge(dt, cl[, .(M = metabolite, cluster)], by = "M", all.x = TRUE)[is.na(cluster), cluster := paste0("u_", M)]
  dt[order(p)][!duplicated(cluster), M]
}

serial_pair <- function(EXPO, OUTC, iE, xE, xY, tot, pmc) {
  set.seed(1)
  X <- list(i = iE, x = xE, name = EXPO, fam = "trait", key = paste("trait", EXPO))
  Y <- list(i = NULL, x = xY, name = OUTC, fam = "trait", key = paste("trait", OUTC))
  rob <- function(v) v %in% c(TRUE, "TRUE")
  A <- function(fam) mr[analysis == paste0("A_trait_to_", fam) & exposure == EXPO & fdr < SER_FDR, .(M = outcome, p, robust)]
  B <- function(fam, to) mr[analysis == paste0("B_", fam, "_to_trait") & outcome == to & fdr < SER_FDR, .(M = exposure, p, robust)]
  pa <- A("protein")[rob(robust), M]; pb <- B("protein", OUTC)[rob(robust), M]
  ma <- one_per_cluster(A("metabolite")); mb <- one_per_cluster(B("metabolite", OUTC))
  mods <- if (nrow(pmc) && "module_ok" %in% names(pmc)) pmc[module_ok & (pA < MED_P | pB < MED_P), M] else character()
  trs <- setdiff(INDEP_TRAITS, c(EXPO, OUTC, "CAD"))   # CAD never a chain node: CAD -> anything is medication-confounded (statins)
  # upstream: omics -> X, and proteins -> that metabolite
  up_p <- B("protein", EXPO)[rob(robust), M]; up_m <- one_per_cluster(B("metabolite", EXPO))
  up_pm <- if (length(up_m)) mr[analysis == "C_protein_to_metabolite" & outcome %in% up_m & fdr < SER_FDR & rob(robust), unique(exposure)] else character()
  mk <- function(v, fam) Filter(Negate(is.null), lapply(unique(v), get_node, fam = fam))
  DP <- c(mk(trs, "trait"), mk(union(pa, pb), "protein"), mk(union(ma, mb), "metabolite"), mk(mods, "protein_module"))
  UP <- c(mk(trs, "trait"), mk(union(up_p, up_pm), "protein"), mk(up_m, "metabolite"))
  cat(sprintf("serial %s -> %s: pool downstream %d (proteins %d, metabolites %d, modules %d, traits %d), upstream %d\n",
              EXPO, OUTC, length(DP), length(union(pa, pb)), length(union(ma, mb)), length(mods), length(trs), length(UP)))
  sig <- function(u, v) { if (!link_ok(u$fam, v$fam)) return(FALSE); l <- get_link(u, v); !is.na(l$p) && l$p < MED_P }
  toY <- function(u) sig(u, Y)
  up_rank <- function(n) if (n$key == X$key) 3 else if (n$fam %in% c("protein", "protein_module")) 1 else if (n$fam == "metabolite") 2 else 0
  chains <- list()
  dfs <- function(path, seenX) {
    last <- path[[length(path)]]; keys <- vapply(path, `[[`, "", "key")
    if (seenX && length(path) >= 2 && !(length(path) == 2 && path[[1]]$key == X$key) && toY(last)) chains[[length(chains) + 1]] <<- path
    if (length(path) >= SER_MAXN) return(invisible())
    nxt <- if (seenX) DP else c(list(X), UP)
    for (v in nxt) {
      if (v$key %in% keys || v$key == Y$key) next
      # upstream part (before X) is ordered: [protein/module ->] [metabolite ->] X, or one trait -> X
      if (!seenX && (last$fam == "trait" && v$key != X$key || v$fam == "trait" && v$key != X$key || up_rank(v) <= up_rank(last))) next
      if (!sig(last, v)) next
      dfs(c(path, list(v)), seenX || v$key == X$key)
    }
  }
  dfs(list(X), TRUE)                                   # downstream chains start at X
  for (u in UP) dfs(list(u), FALSE)                     # upstream chains must reach X (seenX), then may continue
  chains <- Filter(function(p) any(vapply(p, `[[`, "", "key") == X$key), chains)
  if (!length(chains)) { cat("serial: no chain with every link p <", MED_P, "\n"); return(data.table()) }
  # rank by weakest link (incl. last -> Y univariable). Selection is STRATIFIED by chain type (direction + node
  # families, e.g. "downstream trait>protein_module>metabolite"): a plain top-N let one strong link type fill the budget
  # (upstream single cis-pQTL -> T2D chains; X -> T2D -> metabolite chains) and the X -> module -> metabolite chains were
  # never fitted. Per type the best SER_TYPE_MIN are fitted first (so a type whose links are all moderate, e.g.
  # X -> module (p ~ 0.003) -> metabolite -> Y, is not crowded out); the rest of the budget goes by weakest link, at most
  # SER_PER_PATTERN per type, upstream at most SER_UP_MAX, in all at most SER_MAX.
  zmin <- vapply(chains, function(p) { ls <- c(Map(get_link, p[-length(p)], p[-1]), list(get_link(p[[length(p)]], Y)))
                                        min(vapply(ls, function(l) abs(l$b / l$se), 1)) }, 1)
  ct <- data.table(j = seq_along(chains), z = zmin,
                   dir = vapply(chains, function(p) if (p[[1]]$key == X$key) "downstream" else "upstream", ""),
                   fam = vapply(chains, function(p) paste(vapply(p, `[[`, "", "fam"), collapse = ">"), ""))
  ct[, type := paste(dir, fam)][, n_type := .N, by = type]
  ct[, rk := frank(-z, ties.method = "first"), by = type]
  cand <- ct[rk <= SER_PER_PATTERN]
  up <- cand[dir == "upstream"][order(rk > SER_TYPE_MIN, -z)][seq_len(min(.N, SER_UP_MAX))]
  sel <- rbind(cand[dir == "downstream"], up)[order(rk > SER_TYPE_MIN, -z)][seq_len(min(.N, SER_MAX))]
  n_found <- length(chains); chains <- chains[sel$j]; ntype <- setNames(sel$n_type, as.character(seq_len(nrow(sel))))
  cat("serial: chains found", n_found, "| fitted", length(chains), "| types", uniqueN(ct$type), "\n")
  print(ct[, .(found = .N, fitted = sum(j %in% sel$j)), by = type][order(-fitted)])
  res <- lapply(seq_along(chains), function(ci) { p <- chains[[ci]]
    k <- length(p); nm <- vapply(p, `[[`, "", "name"); fm <- vapply(p, `[[`, "", "fam")
    ls <- Map(get_link, p[-k], p[-1]); rv <- Map(function(u, v) get_link(v, u), p[-k], p[-1])
    pc <- diag(k); for (a in seq_len(k)) for (b in seq_len(k)) if (a < b) pc[a, b] <- pc[b, a] <- zcor(p[[a]], p[[b]])
    ft <- tryCatch(fit_mvmr(p[[1]]$i, p[[1]]$x, xY, lapply(p[-1], `[[`, "i"), lapply(p[-1], `[[`, "x"), pcor = pc), error = function(e) list(ok = FALSE, nsnp = NA))
    kind <- vapply(seq_len(k - 1), function(j) if (fm[j] %in% UKB_FAM && fm[j + 1] %in% UKB_FAM) "UKB_overlap" else "clean", "")
    lb <- vapply(ls, `[[`, 1, "b"); lse <- vapply(ls, `[[`, 1, "se"); lp <- vapply(ls, `[[`, 1, "p")
    rp <- vapply(rv, `[[`, 1, "p"); oF <- vapply(ls, `[[`, 1, "F")
    lrob <- vapply(ls, function(l) !is.na(l$p_steiger) && l$p_steiger < MED_P && (is.na(l$p_nogws) || l$p_nogws < MED_P), TRUE)
    ok_ord <- is.na(rp) | rp >= MED_P | lp < rp
    base <- data.table(exposure = EXPO, outcome = OUTC, direction = if (p[[1]]$key == X$key) "downstream" else "upstream",
      chain = paste(c(nm, OUTC), collapse = " > "), families = paste(fm, collapse = ">"), n_nodes = k,
      link_b = paste(signif(lb, 3), collapse = ";"), link_p = paste(signif(lp, 2), collapse = ";"),
      reverse_p = paste(signif(rp, 2), collapse = ";"), link_kind = paste(kind, collapse = ";"),
      n_overlap_links = sum(kind == "UKB_overlap"),
      max_overlap_bias = if (any(kind == "UKB_overlap")) max(1 / oF[kind == "UKB_overlap"]) else NA_real_,
      links_robust = all(lrob), order_ok = all(ok_ord),
      pm_links = { ix <- which(fm[-k] == "protein" & fm[-1] == "metabolite"); paste(nm[ix], nm[ix + 1], sep = ">", collapse = ";") },
      ukb_pcor = if (k > 1) paste(signif(pc[upper.tri(pc)], 2), collapse = ";") else "")
    if (!isTRUE(ft$ok)) return(cbind(base, note = "mvmr_too_few_snps"))
    d_b <- ft$b[k]; d_se <- ft$se[k]
    s <- mc_prod(c(lb, d_b), c(lse, d_se))
    totb <- if (base$direction == "downstream") tot$b else get_link(p[[1]], Y)$b
    cbind(base, data.table(mvmr_nsnp = ft$nsnp, node_b_mvmr = paste(signif(ft$b, 3), collapse = ";"),
      node_p_mvmr = paste(signif(ft$p, 2), collapse = ";"), condF = paste(round(ft$condF, 1), collapse = ";"),
      condF_min = suppressWarnings(min(ft$condF, na.rm = TRUE)),
      condF_mediators = suppressWarnings(min(ft$condF[-1], na.rm = TRUE)),   # nodes after the first (MD's own condF is ~6 anyway) d_last_b = d_b, d_last_se = d_se, d_last_p = ft$p[k],
      serial = s$est, serial_se = s$se, serial_lo = s$lo, serial_hi = s$hi, serial_p = s$p,
      total = totb, prop_of_total = if (base$direction == "downstream") s$est / totb else NA_real_,   # upstream: total of first node is often ~0
      n_chains_found = n_found, n_type_found = ntype[[as.character(ci)]], Q_mvmr_p = ft$Q_p, note = ""))
  })
  r <- rbindlist(res, fill = TRUE)
  if ("serial_p" %in% names(r)) {
    r[, serial_fdr := p.adjust(serial_p, "BH")]
    r[, note := trimws(paste(note, fifelse(!order_ok, "order_unclear(reverse MR as strong)", ""),
                                   fifelse(!links_robust, "link_not_robust(Steiger/outcome-GWS)", ""),
                                   fifelse(is.finite(condF_mediators) & condF_mediators < MIN_F, "weak_conditional_F(mediator)", ""),
                                   fifelse(n_overlap_links > 0, "UKB_overlap_link(see coloc)", "")))]
    r <- r[order(serial_p)]
  }
  fwrite(r, file.path(od, sprintf("serial_%s_to_%s.tsv", EXPO, OUTC)), sep = "\t")
  if ("serial_p" %in% names(r)) print(head(r[, .(chain = substr(chain, 1, 70), serial = signif(serial, 3), serial_p = signif(serial_p, 2),
                                                    prop = round(prop_of_total, 3), order_ok, links_robust, condF_med = round(condF_mediators, 1))], 10))
  r
}
