#!/bin/bash
# MR / coloc / MVMR pipeline on full (non-munged) GRCh37 sumstats -> SLURM job chain.
# Usage: bash run_mr.sh --sif /path/physact_metabo.sif [--account p33] [--partition normal] [options]
# Path options (override config.R defaults):
#   --trait-dir DIR  --trait-pattern '%s.STD'   --metab-dir DIR  --metab-pattern '%s.full.sumstats.gz'
#   --protein-dir DIR  --protein-glob '\.tar\.GRCh37\.nomhc\.gz$'  --protein-list FILE  --metab-list FILE
#   --out-dir DIR  --gsem-dir DIR (Genomic SEM results folder with *_gsem_wide.csv, for triangulation)
# Container: --bind DIR (default /cluster/projects/p33)  --tmp-dir DIR (default ./tmp in this folder)
# Other: --cores N (step 5, default 8)  --coloc-tasks N (default 40)  --from STEP (2-8, skip earlier steps)
#        --check-only (run step 1 only: manifests + input report, submit nothing)  --yes (no prompt)
set -euo pipefail
cd "$(dirname "$0")"; export MR_PKG="$PWD"
ACC=p33; PART=""; SIF=""; BIND0=/cluster/projects/p33; TMPROOT=""; CHECK_ONLY=0; YES=0; CORES=8; NCOLOC=40; FROM=2; APPT="${APPTAINER_MODULE:-}"
ab() { mkdir -p "$1" 2>/dev/null || true; readlink -f "$1"; }
while [ $# -gt 0 ]; do case $1 in
  --account) ACC=$2; shift 2;; --partition) PART="--partition=$2"; shift 2;; --sif) SIF=$(readlink -f "$2"); shift 2;;
  --trait-dir) export MR_TRAIT_DIR=$(readlink -f "$2"); shift 2;; --trait-pattern) export MR_TRAIT_PATTERN=$2; shift 2;;
  --metab-dir) export MR_METAB_DIR=$(readlink -f "$2"); shift 2;; --metab-pattern) export MR_METAB_PATTERN=$2; shift 2;;
  --protein-dir) export MR_PROTEIN_DIR=$(readlink -f "$2"); shift 2;; --protein-glob) export MR_PROTEIN_GLOB=$2; shift 2;;
  --protein-list) if [ "$2" = all ]; then export MR_PROTEIN_LIST=all; else export MR_PROTEIN_LIST=$(readlink -f "$2"); fi; shift 2;; --metab-list) export MR_METAB_LIST=$(readlink -f "$2"); shift 2;;
  --out-dir) export MR_OUT_DIR=$(ab "$2"); shift 2;; --gsem-dir) export MR_GSEM_DIR=$(readlink -f "$2"); shift 2;;
  --bind) BIND0=$2; shift 2;; --tmp-dir) TMPROOT=$2; shift 2;;
  --cores) CORES=$2; shift 2;; --coloc-tasks) NCOLOC=$2; shift 2;; --from) FROM=$2; shift 2;;
  --check-only) CHECK_ONLY=1; shift;; --yes) YES=1; shift;; *) echo "unknown option $1"; exit 1;; esac; done
[ -n "$SIF" ] || { echo "--sif /path/physact_metabo.sif is required"; exit 1; }
export MR_OUT_DIR=${MR_OUT_DIR:-$PWD/results}; OUTD=$MR_OUT_DIR; mkdir -p logs "$OUTD"
${APPT:+module load $APPT}
# bind /cluster/projects/p33 plus any directory outside it; isolate the container R library from host R_LIBS
BINDS="$BIND0"
for d in "${MR_TRAIT_DIR:-}" "${MR_METAB_DIR:-}" "${MR_PROTEIN_DIR:-}" "$OUTD" "${MR_GSEM_DIR:-}" "$PWD" \
         "$(dirname "${MR_PROTEIN_LIST:-x/x}")" "$(dirname "${MR_METAB_LIST:-x/x}")"; do
  case "$d" in ""|x|"$BIND0"|"$BIND0"/*) ;; /*) BINDS="$BINDS,$d";; *) ;; esac; done   # absolute paths only ("--protein-list all" -> ".")
# R and plink temp files: per-job folders under ./tmp in the working (package) dir; container /tmp is not writable
TMPROOT=${TMPROOT:-$PWD/tmp}; mkdir -p "$TMPROOT"; TMPROOT=$(readlink -f "$TMPROOT")
case "$TMPROOT" in "$BIND0"|"$BIND0"/*|"$PWD"/*) ;; *) BINDS="$BINDS,$TMPROOT";; esac
APX="apptainer exec -B $BINDS"; ENV0="R_LIBS_USER=/nonexistent,R_LIBS="
PRE="set -eu; ${APPT:+module load $APPT;} export MR_PKG=$PWD; cd $PWD;
  export TMPDIR=$TMPROOT/job_\${SLURM_JOB_ID:-x}_\${SLURM_ARRAY_TASK_ID:-0}; mkdir -p \$TMPDIR; trap 'rm -rf \$TMPDIR' EXIT;
  Rscript() { $APX --env $ENV0,TMPDIR=\$TMPDIR $SIF Rscript \"\$@\"; }"

echo "== step 1: manifests + input check =="
LT="$TMPROOT/login_$$"; mkdir -p "$LT"
$APX --env "$ENV0,TMPDIR=$LT" "$SIF" Rscript 01_prepare.R config.R | tee "$OUTD/prepare_report.txt"; rm -rf "$LT"
[ "$CHECK_ONLY" = 1 ] && exit 0
cnt() { awk 'NR>1' "$1" | wc -l; }
NT=$(awk -F'\t' 'NR>1 && $3=="TRUE"' "$OUTD/manifest/traits.tsv" | wc -l)
NM=$(( ($(cnt "$OUTD/manifest/metabolites.tsv") + ${MR_METAB_BATCH:-10} - 1) / ${MR_METAB_BATCH:-10} ))
NP=$(( ($(cnt "$OUTD/manifest/proteins.tsv") + ${MR_PROTEIN_BATCH:-20} - 1) / ${MR_PROTEIN_BATCH:-20} ))
echo "array sizes: traits $NT, metabolite batches $NM, protein batches $NP, coloc tasks $NCOLOC; starting at step $FROM"
if [ "$YES" != 1 ]; then read -r -p "Submit jobs? [y/N] " ans; [ "$ans" = y ] || [ "$ans" = Y ] || exit 0; fi

SB="sbatch --parsable -A $ACC $PART"
dep() { [ -n "$1" ] && echo "-d $2:$1" || true; }
J2=""; J3=""; J4=""; J5=""; J6=""; J7=""
if [ "$FROM" -le 2 ]; then
  a=$($SB -J mr_inst_tr -a 1-$NT -t 02:00:00 --mem-per-cpu=24G -c 1 -o logs/inst_trait_%A_%a.out --wrap "$PRE; Rscript 02_instruments.R config.R trait \$SLURM_ARRAY_TASK_ID")
  b=$($SB -J mr_inst_met -a 1-$NM%30 -t 04:00:00 --mem-per-cpu=24G -c 1 -o logs/inst_met_%A_%a.out --wrap "$PRE; Rscript 02_instruments.R config.R metabolite \$SLURM_ARRAY_TASK_ID")
  c=$($SB -J mr_inst_prot -a 1-$NP%40 -t 04:00:00 --mem-per-cpu=16G -c 1 -o logs/inst_prot_%A_%a.out --wrap "$PRE; Rscript 02_instruments.R config.R protein \$SLURM_ARRAY_TASK_ID")
  J2="$a:$b:$c"
fi
if [ "$FROM" -le 3 ]; then
  J3=$($SB -J mr_collect $(dep "$J2" afterany) -t 03:00:00 --mem-per-cpu=16G -c 1 -o logs/collect_%j.out --wrap "$PRE; Rscript 03_collect_instruments.R config.R")
fi
if [ "$FROM" -le 4 ]; then
  a=$($SB -J mr_ext_tr $(dep "$J3" afterok) -a 1-$NT -t 02:00:00 --mem-per-cpu=24G -c 1 -o logs/ext_trait_%A_%a.out --wrap "$PRE; Rscript 04_extract.R config.R trait \$SLURM_ARRAY_TASK_ID")
  b=$($SB -J mr_ext_met $(dep "$J3" afterok) -a 1-$NM%30 -t 04:00:00 --mem-per-cpu=24G -c 1 -o logs/ext_met_%A_%a.out --wrap "$PRE; Rscript 04_extract.R config.R metabolite \$SLURM_ARRAY_TASK_ID")
  c=$($SB -J mr_ext_prot $(dep "$J3" afterok) -a 1-$NP%40 -t 04:00:00 --mem-per-cpu=16G -c 1 -o logs/ext_prot_%A_%a.out --wrap "$PRE; Rscript 04_extract.R config.R protein \$SLURM_ARRAY_TASK_ID")
  J4="$a:$b:$c"
fi
if [ "$FROM" -le 5 ]; then
  J5=$($SB -J mr_mr $(dep "$J4" afterany) -t 12:00:00 --mem-per-cpu=6G -c $CORES -o logs/mr_%j.out --wrap "$PRE; Rscript 05_mr.R config.R $CORES")
fi
if [ "$FROM" -le 6 ]; then
  J6=$($SB -J mr_coloc $(dep "$J5" afterok) -a 1-$NCOLOC%40 -t 06:00:00 --mem-per-cpu=24G -c 1 -o logs/coloc_%A_%a.out --wrap "$PRE; Rscript 06_coloc.R config.R \$SLURM_ARRAY_TASK_ID $NCOLOC")
fi
if [ "$FROM" -le 7 ]; then
  J7=$($SB -J mr_mvmr $(dep "$J5" afterok) -t 08:00:00 --mem-per-cpu=16G -c 1 -o logs/mvmr_%j.out --wrap "$PRE; Rscript 07_mediation.R config.R")
fi
D8=$(echo "$J6:$J7" | sed 's/^://; s/:$//')
J8=$($SB -J mr_report $(dep "$D8" afterany) -t 00:30:00 --mem-per-cpu=8G -c 1 -o logs/report_%j.out --wrap "$PRE; Rscript 08_report.R config.R")
echo "results -> $OUTD"
echo "submitted: instruments=${J2:-skip} collect=${J3:-skip} extract=${J4:-skip} mr=${J5:-skip} coloc=${J6:-skip} mvmr=${J7:-skip} report=$J8"
