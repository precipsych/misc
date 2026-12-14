# Optional: write the knowledge-based modules for a protein list to a tsv (step 5 builds them itself by default).
# Usage: Rscript tools/build_pathway_modules.R config.R protein_assay_names.txt out.tsv
a <- commandArgs(TRUE); source(a[1]); source(file.path(PKG, "lib.R"))
m <- knowledge_modules(readLines(a[2]), PROT_GMT, PROT_STRING)
fwrite(m, a[3], sep = "\t"); print(m[, .N, by = .(source, module)][, .(modules = .N, median_size = as.numeric(median(N))), by = source])
