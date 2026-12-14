#!/bin/sh
# run_sd_pm_plugin_chains.sh (replication launcher, 2026-11-19). The two S/D posteriors normalized ONCE (run_sd_rwmh.jl),
# which the November runs (2026-11-09) started by hand. Settings from logs_sd/sd_{pm,plugin}_c*.log:
#   SD_MODE=pm      -> julia_hmc/ELBNSPHMC/output_sd_pm/      start values of the per-draw-W chains (run_sd_pt_chains.sh),
#                                                              the W-accuracy test (App. C) and compare_sd_pm_pt.jl (App. C)
#   SD_MODE=plugin  -> julia_hmc/ELBNSPHMC/output_sd_plugin/  orange density of fig:sd_share and "47-53 percent" (Sec. 4)
#   seeds 1-4 with SD_START_ROW 0, 2500, 5000, 7500 (row 0 = the Dynare S/D mode in stageC/point_sdsw_A_tau0.02.csv,
#   otherwise that row of stageC/draws_upd66_10k.csv); M = 50, tau = 0.02, 5,000 adaptive + 40,000 kept draws, thin 10
#   (the script defaults, set explicitly below; 4,000 kept draws per chain).
# Needs the Updated draws 7_consolidated_applications/fit_eval/s66final/p6_2026-10-30/stageC/draws_upd66_10k.csv
# (not shipped; produced by the Updated column, see README) for the proposal covariance and the start rows.
# Runtime in the November runs (4 chains at once, 12-core Apple M4 Max): pm about 5,600 s per chain, plugin about
# 3,850 s per chain. Always OPENBLAS_NUM_THREADS=1 (about 40x faster when chains run concurrently). Do not run MATLAB
# next to these chains unless it is niced or limited with maxNumCompThreads.
# Usage (from anywhere):  sh run_sd_pm_plugin_chains.sh          4 chains at once (as in the November runs)
#                         PARALLEL=0 sh run_sd_pm_plugin_chains.sh   one chain after another
cd "$(dirname "$0")" || exit 1
. ../../config.env
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 SD_M=50 SD_TAU=0.02 SD_ADAPT=5000 SD_KEEP=40000 SD_THIN=10
mkdir -p logs_replication
job() { # mode seed start-row
  SD_MODE=$1 SD_SEED=$2 SD_START_ROW=$3 "$JULIA_BIN" --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G run_sd_rwmh.jl \
    > logs_replication/sd_$1_c$2.log 2>&1
}
for mode in pm plugin; do
  for k in 1 2 3 4; do
    if [ "${PARALLEL:-1}" = 1 ]; then job $mode $k $(( (k - 1) * 2500 )) & else job $mode $k $(( (k - 1) * 2500 )); fi
  done
  wait
done
echo "==SD PM/PLUGIN DONE==" > logs_replication/sd_pm_plugin.done
