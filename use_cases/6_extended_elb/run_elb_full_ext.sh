#!/bin/sh
# 2026-11-12: extension of the 1966-2025 ELB chains (max R-hat 1.12 after 200k): resume each chain from its last draw,
# 20k adapt + 400k kept, thin 100 -> output_elb_full_ext.
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 EF_JOB=run EF_SPEC=elb EF_ADAPT=20000 EF_KEEP=400000 EF_THIN=100 EF_TAG=_ext
for c in 1 2 3 4; do EF_CHAIN=$c EF_SEED=$((20261130+c)) EF_START_CSV=julia_hmc/ELBNSPHMC/output_elb_full/draws_seed$((20261120+c)).csv \
  julia --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G run_elb_full_rwmh.jl > logs_elb_full/elb_ext_c$c.log 2>&1 & done; wait
echo done > logs_elb_full/ext.done
