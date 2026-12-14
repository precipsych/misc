# Step 4 (array): look up every instrument SNP (union) in each file -> small per-file extracts used as outcomes.
# Usage: Rscript 04_extract.R config.R <trait|metabolite|protein> <batch>
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R"))
fam <- a[2]; b <- as.integer(a[3])
md <- file.path(OUT_DIR, "manifest")
man <- switch(fam, trait = fread(file.path(md, "traits.tsv"))[exists == TRUE],
              metabolite = fread(file.path(md, "metabolites.tsv")), protein = fread(file.path(md, "proteins.tsv")))
bs <- switch(fam, trait = 1L, metabolite = METAB_BATCH, protein = PROTEIN_BATCH)
idx <- split(seq_len(nrow(man)), ceiling(seq_len(nrow(man)) / bs))
if (b > length(idx)) { cat("nothing to do\n"); quit(save = "no") }
man <- man[idx[[b]]]
uf <- file.path(OUT_DIR, "instruments", "union_snps.txt"); U <- readLines(uf)
pf <- file.path(OUT_DIR, "instruments", "union_proxies.rds"); px <- if (USE_PROXIES && file.exists(pf)) readRDS(pf) else NULL
U_md5 <- paste(unname(tools::md5sum(uf)), if (is.null(px)) "noproxy" else unname(tools::md5sum(pf)))    # inputs that define an extract
od <- file.path(OUT_DIR, "extract", fam); dir.create(od, recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(man))) {
  out <- file.path(od, paste0(man$name[i], ".rds"))
  fi <- file.info(man$file[i]); key <- paste(U_md5, man$file[i], fi$size, as.numeric(fi$mtime))   # SNP set + proxies + source file
  if (file.exists(out)) {                    # redo if any of these changed, or P was read as text (older version)
    o <- readRDS(out); if (identical(attr(o, "union_md5"), key) && is.numeric(o$P)) next
  }
  d <- tryCatch(read_any(fam, man$name[i], man$file[i]), error = function(e) NULL)
  if (is.null(d)) { message("read error: ", man$name[i]); next }
  x <- with_proxies(d, U, px); setattr(x, "union_md5", key); saveRDS(x, out)
  cat(man$name[i], sum(d$SNP %in% U), "of", length(U), "+", sum(!is.na(x$proxy_snp)), "proxies\n"); rm(d); gc(verbose = FALSE)
}
cat("done", fam, "batch", b, "\n")
