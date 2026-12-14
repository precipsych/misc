# Step 1: manifests + input check (fast; runs on the login node through run_mr.sh, or alone).
# Usage: Rscript 01_prepare.R config.R
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R"))
md <- file.path(OUT_DIR, "manifest"); dir.create(md, recursive = TRUE, showWarnings = FALSE)

# Traits
tr <- data.table(name = TRAITS, file = file.path(TRAIT_DIR, sprintf(TRAIT_PATTERN, TRAITS)))
tr[, exists := file.exists(file)]

# Metabolites
mets <- readLines(METAB_LIST); mets <- mets[nzchar(mets)]
me <- data.table(name = mets, file = file.path(METAB_DIR, sprintf(METAB_PATTERN, mets)))
me[, exists := file.exists(file)]

# Proteins: <GENE>_<UniProt>_<OID>_v1_<Panel>.tar.GRCh37.nomhc.gz ; gene = part before the first "_"
pf <- list.files(PROTEIN_DIR, PROTEIN_GLOB, full.names = TRUE)
pr <- data.table(file = pf, assay = sub(PROTEIN_GLOB, "", basename(pf)))
pr[, gene := sub("_.*", "", assay)]
pr[, uniprot := vapply(strsplit(assay, "_"), function(x) if (length(x) >= 2) x[2] else NA_character_, "")]
pr[, panel := vapply(strsplit(assay, "_"), function(x) x[length(x)], "")]
if (nzchar(PROTEIN_LIST) && !file.exists(PROTEIN_LIST)) stop("protein list not found: ", PROTEIN_LIST, " (use --protein-list all for every assay)")
want <- if (file.exists(PROTEIN_LIST)) { w <- readLines(PROTEIN_LIST); w[nzchar(w)] } else unique(pr$gene)
missing_prot <- setdiff(want, pr$gene)
pr <- pr[gene %in% want]
pr[, name := if (.N > 1) paste(gene, panel, sep = "__") else gene, by = gene]    # unique label per assay
# cis window from NCBI37.3 gene locations. NCBI37.3 uses old symbols (e.g. CTGF for CCN2), so match on Entrez ID:
# Entrez from the current symbol, else the UniProt ID in the file name, else a unique alias (org.Hs.eg.db, offline);
# plain symbol match as the last resort.
gl <- fread(GENE_LOC, header = FALSE, col.names = c("entrez", "chr", "start", "end", "strand", "symbol"))
gl[, entrez := as.character(entrez)]
ez <- function(keys, type) {
  keys <- unique(na.omit(keys)); if (!length(keys)) return(data.table(key = character(), entrez = character()))
  m <- tryCatch(suppressMessages(as.data.table(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys, "ENTREZID", type))),
                error = function(e) data.table())
  if (!nrow(m)) return(data.table(key = character(), entrez = character()))
  setnames(m, c("key", "entrez")); m <- m[!is.na(entrez) & entrez %in% gl$entrez]
  m[, n := .N, by = key][n == 1, .(key, entrez)]                     # unambiguous matches only
}
have_org <- requireNamespace("org.Hs.eg.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)
pr[, `:=`(entrez = NA_character_, map_method = NA_character_)]
if (have_org) suppressWarnings({
  for (tp in list(c("SYMBOL", "gene", "symbol"), c("UNIPROT", "uniprot", "uniprot"), c("ALIAS", "gene", "alias"))) {
    m <- ez(pr[is.na(entrez), get(tp[2])], tp[1])
    pr[is.na(entrez), c("entrez", "map_method") := .(m$entrez[match(get(tp[2]), m$key)], fifelse(get(tp[2]) %in% m$key, tp[3], NA_character_))]
  }
}) else cat("note: org.Hs.eg.db not available, matching gene symbols directly\n")
glu <- gl[!duplicated(symbol)]
pr[is.na(entrez) & gene %in% glu$symbol, `:=`(entrez = glu$entrez[match(gene, glu$symbol)], map_method = "symbol_direct")]
pr <- merge(pr, gl[!duplicated(entrez), .(entrez, chr, start, end, loc_symbol = symbol)], by = "entrez", all.x = TRUE)
pr[, `:=`(cis_chr = chr, cis_from = pmax(0, start - CIS_WINDOW), cis_to = end + CIS_WINDOW)]
pr[, mapped := !is.na(cis_chr)]
pr <- pr[order(gene, panel)]

fwrite(tr, file.path(md, "traits.tsv"), sep = "\t")
fwrite(me[exists == TRUE], file.path(md, "metabolites.tsv"), sep = "\t")
fwrite(pr, file.path(md, "proteins.tsv"), sep = "\t")

# ---- report ----
cat("== Traits ==\n"); for (i in seq_len(nrow(tr))) cat(sprintf("%-8s %-10s %s\n", if (tr$exists[i]) "OK" else "MISSING", tr$name[i], tr$file[i]))
cat(sprintf("\n== Metabolites: %d/%d files found in %s\n", sum(me$exists), nrow(me), METAB_DIR))
if (any(!me$exists)) cat("   missing e.g.:", head(me$name[!me$exists], 5), "\n")
cat(sprintf("\n== Proteins: %d assay files for %d/%d requested genes in %s\n", nrow(pr), uniqueN(pr$gene), length(want), PROTEIN_DIR))
if (length(missing_prot)) cat("   genes without a file e.g.:", head(missing_prot, 8), sprintf("(%d total)\n", length(missing_prot)))
dup <- pr[, .N, by = gene][N > 1]
if (nrow(dup)) cat(sprintf("   %d genes measured by >1 assay (kept separately, e.g. %s)\n", nrow(dup), paste(head(pr[gene %in% dup$gene, name], 4), collapse = ", ")))
cat(sprintf("   cis window (+/- %d kb) mapped for %d/%d assays; unmapped: %s\n", CIS_WINDOW / 1000, sum(pr$mapped), nrow(pr),
            paste(pr$gene[!pr$mapped], collapse = ", ")))
ren <- pr[mapped == TRUE & loc_symbol != gene]
if (nrow(ren)) cat(sprintf("   %d mapped under an older NCBI37.3 symbol, e.g. %s\n", nrow(ren),
                           paste(head(paste0(ren$gene, "=", ren$loc_symbol), 8), collapse = ", ")))
cat("\n== Reference ==\n")
for (f in c(paste0(REF_BFILE, c(".bed", ".bim", ".fam")), GENE_LOC)) cat(sprintf("%-8s %s\n", if (file.exists(f)) "OK" else "MISSING", f))
cat(sprintf("plink: %s\n", if (nzchar(Sys.which(PLINK))) Sys.which(PLINK) else "NOT FOUND"))

# peek at one file of each type (header + first row, effect-size scale)
peek <- function(lbl, f, reader) if (length(f) && file.exists(f[1])) {
  d <- reader(f[1]); cat(sprintf("\n-- %s (%s): %d rows; median |BETA| %.4f; EAF missing %.0f%%\n", lbl, basename(f[1]), nrow(d),
                                median(abs(d$BETA)), 100 * mean(is.na(d$EAF)))); print(head(d, 2))
}
peek("trait MD (first 2e5 rows)", tr[name == "MD" & exists, file], function(f) read_trait("MD", f, nrows = 2e5))
peek("metabolite (first 2e5 rows)", me[exists == TRUE, file], function(f) read_metab("x", f, nrows = 2e5))
peek("protein (first 2e5 rows)", pr$file, function(f) read_protein(f, nrows = 2e5))
ok <- nzchar(Sys.which(PLINK)) && all(tr$exists) && sum(me$exists) > 0 && nrow(pr) > 0 && all(file.exists(paste0(REF_BFILE, ".bed")))
cat(if (ok) "\nAll required inputs found.\n" else "\nFix MISSING inputs first.\n")
