#!/bin/sh
# run_sd_pt_chains.sh (replication launcher, 2026-11-19). Column S/D of Table 2: the supply-demand narrative with the
# kernel normalized at each draw, W(theta) by direct Monte Carlo over 1,000 fixed shock paths (run_sd_rwmh_pt.jl,
# SD_WMODE=crn). The November chains (2026-11-17) were started by hand; settings from logs_sd_pt/chain_seed*.log
# ("M=50 tau=0.020", "nW 1000", "kept 4000") and the script header:
#   SD_WMODE=crn, SD_WN=1000 (the script default is 200: SD_WN MUST be set), M = 50, tau = 0.02,
#   5,000 adaptive + 40,000 kept draws, thin 10, in-chain W check every 100 iterations, seeds 1-4.
# Start: the last draw of julia_hmc/ELBNSPHMC/output_sd_pm/draws_seed<k>.csv, which the script reads unconditionally
# (run run_sd_pm_plugin_chains.sh first). Proposal covariance: stageC/draws_upd66_10k.csv (Updated draws).
# Output: julia_hmc/ELBNSPHMC/output_sd_pt/draws_seed<k>.csv (theta, lp, logS, logW, share) and wcheck_seed<k>.csv.
# Runtime in the November runs: 8,780-8,950 s per chain with 4 chains at once. OPENBLAS_NUM_THREADS=1 always.
# App. C (tab:w_accuracy): WTEST=1 instead runs the accuracy test of W_hat and exits (logs_sd_pt/wtest.log). The
# shipped wtest.log reports "crn n=200", i.e. that test ran with the default SD_WN=200 and SD_SEED=1 (theta = last
# draws of output_sd_pm seeds 1 and 2); the launcher reproduces those settings.
# Usage:  sh run_sd_pt_chains.sh            4 chains at once (as in the November runs)
#         PARALLEL=0 sh run_sd_pt_chains.sh   one after another
#         WTEST=1 sh run_sd_pt_chains.sh      W accuracy test only (minutes)
cd "$(dirname "$0")" || exit 1
. ../../config.env
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 SD_M=50 SD_TAU=0.02 SD_ADAPT=5000 SD_KEEP=40000 SD_THIN=10 SD_CHECK=100 SD_WMODE=crn
mkdir -p logs_replication
if [ "${WTEST:-0}" = 1 ]; then
  SD_WTEST=1 SD_SEED=1 "$JULIA_BIN" --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G run_sd_rwmh_pt.jl > logs_replication/wtest.log 2>&1
  exit $?
fi
job() { SD_WN=1000 SD_SEED=$1 "$JULIA_BIN" --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G run_sd_rwmh_pt.jl \
          > logs_replication/sd_pt_seed$1.log 2>&1; }
for k in 1 2 3 4; do
  if [ "${PARALLEL:-1}" = 1 ]; then job $k & else job $k; fi
done
wait
echo "==SD PT DONE==" > logs_replication/sd_pt.done
