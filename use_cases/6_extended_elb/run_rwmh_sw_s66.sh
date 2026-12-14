#!/bin/sh
# 2026-10-27 (SW07 data rebuild, patch_sw07_data_2026_10_27.m): ELB 1966-2019, E+I 1966-2019, E+I 1966-2004 Julia BK-RWMH,
# 4 chains each in turn, 100k adapt + 1M kept, thin 100 (as run_rwmh_nh_s66.sh, 2026-10-23). Starts = the highest-log-
# posterior draw of each chain of the corresponding corrected-hours run (make_sw_starts.m -> sw_starts_<spec>.csv, row k =
# chain k): "starting from the current mode as guess". Data: julia_hmc/ELBNSPHMC/src/data.jl -> usmodel_data_extended_with_emobs.mat
# (rebuilt). Output suffix _sw_c<k>. Copyright 2026 Z. Jakab & M. Farkas.
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 NSP_RWMH_ADAPT=100000 NSP_RWMH_KEEP=1000000 NSP_RWMH_THIN=100 NSP_RWMH_PRINT=100
B=julia_hmc/ELBNSPHMC
job() { # script spec starts chain seed log
  NSP_RWMH_INIT_CSV=$3 NSP_RWMH_INIT_ROW=$4 NSP_RWMH_SPEC=$2 NSP_RWMH_TAG=_sw_c$4 NSP_RWMH_SEED=$5 \
    julia --project=$B --heap-size-hint=3G $1 > $6 2>&1
}
for c in 1 2 3 4; do job run_elb_rwmh_2019_s66.jl elb sw_starts_elb.csv $c $((20261270+c)) elb_rwmh_s66_sw_c$c.log & done; wait
for c in 1 2 3 4; do job run_elb_rwmh_2019_s66.jl ei sw_starts_ei.csv $c $((20261275+c)) ei_rwmh_s66_sw_c$c.log & done; wait
for c in 1 2 3 4; do job run_elb_rwmh_2004_s66.jl ei sw_starts_ei2004.csv $c $((20261275+c)) ei2004_rwmh_sw_c$c.log & done; wait
echo "==SW RWMH ALL DONE==" > rwmh_sw_s66.done
