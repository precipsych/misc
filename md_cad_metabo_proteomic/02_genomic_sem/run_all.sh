#!/bin/bash
# Submit everything to SLURM.
# Usage: bash run_all.sh --account p33 --sif /path/physact_metabo.sif [--partition normal] [path options]
#    or: bash run_all.sh --account p33 --rmodule R/<version> [path options]          (after 00_install.sh)
# Path options (override config.R defaults):
#   --protein-dir DIR  --protein-pattern '%s_munged.sumstats.gz'  --protein-list FILE
#   --metabolite-dir DIR  --metabolite-pattern '%s.full.LDSR.sumstats.gz'  --metabolite-list FILE
#   --sumstats-dir DIR (traits; MVPA/LST under DIR/mvpa)  --ld-dir DIR  --out-dir DIR  --batch-size N
#   --check-only   only verify that all inputs exist, submit nothing
set -euo pipefail
cd "$(dirname "$0")"; export GSEM_PKG="$PWD"
ACC=p33; PART=""; RMOD=""; SIF=""; CHECK_ONLY=0; APPT="${APPTAINER_MODULE:-}"
while [ $# -gt 0 ]; do case $1 in --account) ACC=$2; shift 2;; --partition) PART="--partition=$2"; shift 2;; --rmodule) RMOD=$2; shift 2;; --sif) SIF=$(readlink -f "$2"); shift 2;;
  --protein-dir) export GSEM_PROTEIN_DIR=$(readlink -f "$2"); shift 2;; --protein-pattern) export GSEM_PROTEIN_PATTERN=$2; shift 2;;
  --protein-list) export GSEM_PROTEIN_LIST=$(readlink -f "$2"); shift 2;;
  --metabolite-dir) export GSEM_METABOLITE_DIR=$(readlink -f "$2"); shift 2;; --metabolite-pattern) export GSEM_METABOLITE_PATTERN=$2; shift 2;;
  --metabolite-list) export GSEM_METABOLITE_LIST=$(readlink -f "$2"); shift 2;;
  --sumstats-dir) export GSEM_SUMSTATS_DIR=$(readlink -f "$2"); shift 2;; --ld-dir) export GSEM_LD_DIR=$(readlink -f "$2")/; shift 2;;
  --out-dir) mkdir -p "$2"; export GSEM_OUT_DIR=$(readlink -f "$2"); shift 2;; --batch-size) export GSEM_BATCH_SIZE=$2; shift 2;;
  --check-only) CHECK_ONLY=1; shift;; *) echo "unknown $1"; exit 1;; esac; done
BS=${GSEM_BATCH_SIZE:-12}
NP=$(( ($(grep -c . "${GSEM_PROTEIN_LIST:-proteins_901.txt}") + BS - 1) / BS )); NM=$(( ($(grep -c . "${GSEM_METABOLITE_LIST:-metabolites_249.txt}") + BS - 1) / BS ))
OUTD=${GSEM_OUT_DIR:-$PWD/results}; mkdir -p logs "$OUTD"
# bind /cluster plus any overridden input/output dir outside it; isolate container R library
BINDS="/cluster"
for d in "${GSEM_PROTEIN_DIR:-}" "${GSEM_METABOLITE_DIR:-}" "${GSEM_SUMSTATS_DIR:-}" "${GSEM_LD_DIR:-}" "${GSEM_OUT_DIR:-}" \
         "$(dirname "${GSEM_PROTEIN_LIST:-x/x}")" "$(dirname "${GSEM_METABOLITE_LIST:-x/x}")"; do
  case "$d" in ""|x|/cluster/*) ;; *) BINDS="$BINDS,$d";; esac; done
APX="apptainer exec -B $BINDS --env R_LIBS_USER=/nonexistent,R_LIBS="
# env vars are exported, so sbatch (default --export=ALL) and apptainer (passes host env) see them
if [ -n "$SIF" ]; then
  # bind /cluster so p33 sumstats/LD paths resolve inside the container
  PRE="set -eu; ${APPT:+module load $APPT;} export GSEM_PKG=$PWD; cd $PWD; Rscript() { $APX $SIF Rscript \"\$@\"; }"
else
  PRE="set -eu; ${RMOD:+module load $RMOD;} export R_LIBS_USER=$PWD/Rlib GSEM_PKG=$PWD; cd $PWD"
fi
RUN_R() { if [ -n "$SIF" ]; then $APX "$SIF" Rscript "$@"; else Rscript "$@"; fi; }
RUN_R check_paths.R config.R || true
[ "$CHECK_ONLY" = 1 ] && exit 0
read -r -p "Submit jobs? [y/N] " ans; [ "$ans" = y ] || [ "$ans" = Y ] || exit 0
j1=$(sbatch --parsable -A $ACC $PART -J gsem_traits -t 02:00:00 --mem-per-cpu=16G -c 1 -o logs/traits_%j.out --wrap "$PRE;
  Rscript 01_multivariable_ldsc.R config.R $OUTD/ldsc_8traits.rds &&
  Rscript 02_trait_models.R $OUTD/ldsc_8traits.rds $OUTD/trait_models_MVPA_LST MVPA LST > $OUTD/trait_models_MVPA_LST.txt 2>&1 &&
  Rscript 02_trait_models.R $OUTD/ldsc_8traits.rds $OUTD/trait_models_PhysAct_Sedentary PhysAct Sedentary > $OUTD/trait_models_PhysAct_Sedentary.txt 2>&1")
j2=$(sbatch --parsable -A $ACC $PART -J gsem_prot -a 1-$NP%40 -t 03:00:00 --mem-per-cpu=24G -c 1 -o logs/prot_%A_%a.out --wrap "$PRE; Rscript 03_entity_models.R config.R protein \$SLURM_ARRAY_TASK_ID")
j3=$(sbatch --parsable -A $ACC $PART -J gsem_met -a 1-$NM%40 -t 03:00:00 --mem-per-cpu=24G -c 1 -o logs/met_%A_%a.out --wrap "$PRE; Rscript 03_entity_models.R config.R metabolite \$SLURM_ARRAY_TASK_ID")
j4=$(sbatch --parsable -A $ACC $PART -J gsem_collect -d afterany:$j1:$j2:$j3 -t 00:30:00 --mem-per-cpu=8G -o logs/collect_%j.out --wrap "$PRE; Rscript 04_collect.R $OUTD")
echo "results -> $OUTD"; echo "submitted: traits=$j1 proteins=$j2 ($NP tasks) metabolites=$j3 ($NM tasks) collect=$j4"
