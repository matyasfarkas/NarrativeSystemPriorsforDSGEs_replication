#!/bin/sh
# run_ai_gfc_chains.sh (replication launcher, 2026-11-19). Column AI-G of Table 2: the Great Recession narrative elicited
# from the language models (run_ai_rwmh_pt.jl; kernel N(share; 0.625, 0.15) over 2007Q4-2009Q2, shocks eb + eqs,
# observable dy), normalized at each draw by W over 1,000 fixed shock paths. The November chains (2026-11-18) were
# started by hand with the script defaults and AI_SEED=1..4; the logs (logs_ai/chain_seed*.log) confirm
# "M=50 WN=1000 center=0.625 tau=0.150 window 168:174" and "kept 4000". The defaults are set explicitly below:
#   AI_M=50, AI_ADAPT=5000, AI_KEEP=40000, AI_THIN=10, AI_WN=1000, AI_CHECK=100.
# Start: Updated draw round(seed * 10000 / 5) of stageC/draws_upd66_10k.csv, which also gives the proposal covariance
# (not shipped; produced by the Updated column). Output: julia_hmc/ELBNSPHMC/output_ai_gfc/draws_seed<k>.csv.
# Runtime in the November runs: 19,090-19,250 s per chain with 4 chains at once. OPENBLAS_NUM_THREADS=1 always.
# AI-V has no chain: its posterior is the Updated posterior (Sec. 4, sec:ai_prior).
# Usage:  sh run_ai_gfc_chains.sh            4 chains at once (as in the November runs)
#         PARALLEL=0 sh run_ai_gfc_chains.sh   one after another
cd "$(dirname "$0")" || exit 1
. ../../config.env
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 AI_M=50 AI_ADAPT=5000 AI_KEEP=40000 AI_THIN=10 AI_WN=1000 AI_CHECK=100
mkdir -p logs_replication
job() { AI_SEED=$1 "$JULIA_BIN" --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G run_ai_rwmh_pt.jl \
          > logs_replication/ai_gfc_seed$1.log 2>&1; }
for k in 1 2 3 4; do
  if [ "${PARALLEL:-1}" = 1 ]; then job $k & else job $k; fi
done
wait
echo "==AI GFC DONE==" > logs_replication/ai_gfc.done
