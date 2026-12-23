#!/bin/bash -l
# CONTRACTS 5d-vii benchmark on Dardel. Submit from anywhere:
#   sbatch -A naiss2026-3-773 run_benchmark_v3.sbatch
# Four cores for package compilation and MelonnPan's parallel CV; 7.1G keeps billing at
# four cores on the shared partition (888 MB per core). The first run installs packages
# into benchmark/Rlib, which is most of the wall time.
#SBATCH -J ki-benchmark
#SBATCH -p shared
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=7100M
#SBATCH -t 04:00:00
#SBATCH -o slurm-ki-benchmark-%j.out
set -euo pipefail

ROOT="${KI_BENCH_ROOT:-/cfs/klemming/projects/supr/naiss2024-6-169/andnair/benchmark}"
echo "== job ${SLURM_JOB_ID:-interactive} on $(hostname) at $(date -u '+%F %T')Z"
ml cray-R/4.4.0
export TMPDIR="${PDC_TMP:-/cfs/klemming/scratch/${USER:0:1}/${USER}}/tmp"
mkdir -p "$TMPDIR"
cd "$ROOT"
# MelonnPan runs CV on parallel workers; they must see the private library too.
export R_LIBS_USER="$ROOT/Rlib"
start=$(date +%s)
set +e
Rscript --vanilla run_benchmark_v3.R
rc=$?
set -e
echo "== Rscript exited ${rc} after $(( ($(date +%s) - start) / 60 )) min"
exit $rc
