# physact_metabo analysis image (linux/amd64) -> converted to Apptainer SIF for p33 (TSD, offline)
# Contents: R 4.4.2 + Genomic SEM, MR (TwoSampleMR, MendelianRandomization, MVMR, MR-PRESSO, MRlap, CAUSE, RadialMR,
# mr.raps), coloc/susieR/hyprcoloc, LAVA, LCV, MR-BMA, fgsea/clusterProfiler/msigdbr; LDSC (python 2.7 env);
# PLINK 1.9/2, GCTA, MAGMA (+1000G EUR ref, gene locations), SMR, bcftools/htslib; python 3.11 data stack + gseapy; gene-set libraries for offline enrichment.
FROM rocker/r-ver:4.4.2
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      libxml2-dev libcurl4-openssl-dev libssl-dev zlib1g-dev libbz2-dev liblzma-dev libglpk-dev libgmp-dev \
      libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev libpng-dev libtiff5-dev libjpeg-dev \
      libcairo2-dev libxt-dev libgit2-dev libgsl-dev cmake git curl wget unzip bzip2 ca-certificates pigz procps \
      less nano tabix bcftools \
    && rm -rf /var/lib/apt/lists/*

# ---- CRAN (binary packages from the Posit Package Manager snapshot configured by rocker) ----
RUN Rscript -e 'install.packages(c( \
  "plyr","e1071","readr","gdata","lavaan","doParallel","foreach","data.table","stringr","splitstackshape","Matrix", \
  "R.utils","dplyr","iterators","Rcpp","mgsub","simsalapar","remotes","BiocManager","tidyverse","ggplot2","ggrepel", \
  "patchwork","pheatmap","igraph","ggraph","corrplot","circlize","viridis","optparse","argparse","jsonlite","yaml", \
  "MendelianRandomization","mr.raps","coloc","susieR","mixsqp","ashr","intervals","msigdbr","qvalue", \
  "NMF","biclust","dynamicTreeCut","fastcluster","WGCNA","RSpectra","glmnet","writexl","openxlsx","arrow"), Ncpus = 6)' \
 && Rscript -e 'for (p in c("lavaan","data.table","coloc","susieR","MendelianRandomization","msigdbr")) library(p, character.only = TRUE)'

# ---- Bioconductor ----
RUN Rscript -e 'options(repos = c(BiocManager::repositories(), getOption("repos"))); \
  BiocManager::install(c("fgsea","clusterProfiler","org.Hs.eg.db","GO.db","AnnotationDbi","enrichplot","DOSE", \
  "limma","qvalue","GenomicRanges","rtracklayer","snpStats","VariantAnnotation","ComplexHeatmap","WGCNA","impute","preprocessCore"), \
  ask = FALSE, update = FALSE, Ncpus = 6)' \
 && Rscript -e 'library(fgsea); library(clusterProfiler); library(org.Hs.eg.db)'

# ---- Genomic SEM pinned to the same commit as the p33 package ----
COPY GenomicSEM_da95d43.tar.gz /tmp/
RUN R CMD INSTALL /tmp/GenomicSEM_da95d43.tar.gz && rm /tmp/GenomicSEM_da95d43.tar.gz

# ---- GitHub / r-universe packages (git clone + install_local: no GitHub API rate limit) ----
RUN Rscript -e 'options(repos = c(MRCIEU = "https://mrcieu.r-universe.dev", getOption("repos"))); \
  install.packages(c("TwoSampleMR","ieugwasr"), Ncpus = 6); library(TwoSampleMR)' \
 && mkdir -p /opt/src && cd /opt/src \
 && for spec in rondolab/MR-PRESSO WSpiller/MVMR WSpiller/RadialMR n-mounier/MRlap jean997/cause@v1.2.0 josefin-werme/LAVA; do \
      repo=${spec%@*}; ref=$( [ "$spec" != "$repo" ] && echo ${spec#*@} ); d=$(basename $repo); \
      git clone -q --depth 1 ${ref:+--branch $ref} https://github.com/$repo.git $d \
      && sed -i '/^Remotes:/,/^[A-Za-z]/{/^Remotes:/d;/^[[:space:]]/d}' $d/DESCRIPTION \
      && R_REMOTES_NO_ERRORS_FROM_WARNINGS=true Rscript -e "remotes::install_local('$d', dependencies = TRUE, upgrade = 'never', build_vignettes = FALSE, Ncpus = 6)" || exit 1; \
    done \
 && Rscript -e 'for (p in c("TwoSampleMR","MRPRESSO","MVMR","RadialMR","MRlap","cause","LAVA")) library(p, character.only = TRUE)'
# hyprcoloc: heavy Eigen templates -> compile serially with low memory flags (amd64 emulation on the build host)
RUN mkdir -p /root/.R && printf 'CXXFLAGS=-O1 -g0\nCXX11FLAGS=-O1 -g0\nCXX14FLAGS=-O1 -g0\nCXX17FLAGS=-O1 -g0\n' > /root/.R/Makevars \
 && git clone -q --depth 1 https://github.com/jrs95/hyprcoloc.git /opt/src/hyprcoloc \
 && sed -i '/^Remotes:/,/^[A-Za-z]/{/^Remotes:/d;/^[[:space:]]/d}' /opt/src/hyprcoloc/DESCRIPTION \
 && (MAKEFLAGS=-j1 Rscript -e 'remotes::install_local("/opt/src/hyprcoloc", upgrade = "never", build_vignettes = FALSE)' \
     || echo "hyprcoloc deferred to final layer") && rm /root/.R/Makevars

# ---- Script-based methods: LCV, MR-BMA, LDSC source ----
RUN git clone --depth 1 https://github.com/lukejoconnor/LCV.git /opt/LCV \
 && git clone --depth 1 https://github.com/verena-zuber/demo_AMD.git /opt/MR-BMA \
 && git clone --depth 1 https://github.com/bulik/ldsc.git /opt/ldsc

# ---- micromamba: python 3.11 analysis env, python 2.7 LDSC env, bioinformatics binaries ----
ENV MAMBA_ROOT_PREFIX=/opt/conda
RUN curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj -C /usr/local bin/micromamba \
 && micromamba create -y -n py -c conda-forge -c bioconda python=3.11 numpy pandas scipy statsmodels scikit-learn \
      matplotlib seaborn networkx pyarrow openpyxl gseapy requests tqdm jupyterlab umap-learn \
 && micromamba create -y -n ldsc -c conda-forge python=2.7 numpy=1.16 pandas=0.20 scipy=1.2 bitarray=0.8 nose \
 && micromamba create -y -n bio -c conda-forge -c bioconda plink plink2 gcta \
 && micromamba clean -a -y
ENV PATH=/opt/conda/envs/py/bin:/opt/conda/envs/bio/bin:$PATH

# wrappers so the tools are on PATH without activating environments
RUN printf '#!/bin/bash\nexec /opt/conda/envs/ldsc/bin/python /opt/ldsc/ldsc.py "$@"\n' > /usr/local/bin/ldsc.py \
 && printf '#!/bin/bash\nexec /opt/conda/envs/ldsc/bin/python /opt/ldsc/munge_sumstats.py "$@"\n' > /usr/local/bin/munge_sumstats.py \
 && printf '#!/bin/bash\nexec /opt/conda/envs/ldsc/bin/python "$@"\n' > /usr/local/bin/python2-ldsc \
 && chmod +x /usr/local/bin/ldsc.py /usr/local/bin/munge_sumstats.py /usr/local/bin/python2-ldsc

# ---- offline gene-set libraries (Enrichr GMTs) for 05_enrichment.py --gmt-dir /opt/genesets ----
RUN mkdir -p /opt/genesets && cd /opt/genesets && for L in MSigDB_Hallmark_2020 Reactome_2022 GO_Biological_Process_2023 \
      GO_Molecular_Function_2023 GO_Cellular_Component_2023 KEGG_2021_Human WikiPathway_2023_Human \
      GTEx_Tissue_Expression_Up HPA_Tissue_Specificity_2023 DisGeNET; do \
      curl -fsSL "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=$L" -o $L.gmt || echo "skip $L"; done \
 && ls -la /opt/genesets

# ---- late fixes (kept as separate layers to preserve build cache) ----
RUN Rscript -e 'options(repos = c(BiocManager::repositories(), getOption("repos"))); \
  BiocManager::install(c("Biobase","NMF","WGCNA"), ask = FALSE, update = FALSE, Ncpus = 6)' \
 && Rscript -e 'library(NMF); library(WGCNA)'

# ---- MAGMA v1.10 (static) + gene locations + 1000G EUR reference; SMR 1.4.3 ----
# NOTE: MAGMA binaries may not be redistributed (author's licence): keep this image private to your group.
RUN mkdir -p /opt/magma /opt/ref && cd /opt/magma \
 && curl -fsSL -o magma.zip https://github.com/cadeleeuw/MAGMA/raw/main/program/magma_v1.10_static.zip \
 && unzip -q magma.zip && rm magma.zip && chmod +x /opt/magma/magma* \
 && ln -sf /opt/magma/magma /usr/local/bin/magma \
 && for f in NCBI37.3.gene.loc NCBI38.gene.loc posthoc_qc.zip; do curl -fsSL -o /opt/magma/$f https://github.com/cadeleeuw/MAGMA/raw/main/auxiliary/$f; done \
 && curl -fsSL -o /tmp/g1000_eur.zip https://zenodo.org/api/records/24716621/files/g1000_eur.zip/content \
 && unzip -q /tmp/g1000_eur.zip -d /opt/ref/ && rm /tmp/g1000_eur.zip && ls -la /opt/magma /opt/ref /opt/ref/* | head -30 \
 && magma --version 2>&1 | head -2
RUN mkdir -p /opt/smr && cd /opt/smr \
 && curl -fsSL -o smr.zip https://yanglab.westlake.edu.cn/software/smr/download/smr-1.4.3-linux-x86_64.zip \
 && unzip -q smr.zip && rm -rf smr.zip __MACOSX smr-1.4.3-linux-x86_64/.DS_Store \
 && chmod +x smr-1.4.3-linux-x86_64/smr && ln -sf /opt/smr/smr-1.4.3-linux-x86_64/smr /usr/local/bin/smr \
 && smr 2>&1 | head -5

# ---- hyprcoloc: patch for Eigen 3.4 (RcppEigen >= 0.3.4) -- double-typed matrix indices are cast to Eigen::Index ----
RUN cd /opt/src/hyprcoloc/src \
 && sed -i -E 's/(snps1?\([^)]*\)-1)/(Eigen::Index)(\1)/g' align2.cpp regional2.cpp \
 && cd /opt/src && MAKEFLAGS=-j2 R CMD INSTALL hyprcoloc \
 && Rscript -e 'library(hyprcoloc); example(hyprcoloc, echo = FALSE); cat("hyprcoloc OK\n")'

# ---- record versions ----
RUN { echo "built: $(date -u +%F)"; R --version | head -1; \
      Rscript -e 'ip <- installed.packages()[, c("Package","Version")]; write.table(ip, sep = "\t", quote = FALSE, row.names = FALSE)'; \
      /opt/conda/envs/py/bin/python -m pip list 2>/dev/null; plink --version; plink2 --version; gcta64 --version 2>&1 | head -3; \
      bcftools --version | head -1; magma --version 2>&1 | head -1; smr 2>&1 | grep -i version | head -1; /opt/conda/envs/ldsc/bin/python --version 2>&1; \
      for d in LCV MR-BMA ldsc; do echo "$d $(git -C /opt/$d rev-parse --short HEAD)"; done; } > /opt/VERSIONS.txt 2>&1

ENV OMP_NUM_THREADS=1 R_LIBS_USER="" LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8
CMD ["bash"]
