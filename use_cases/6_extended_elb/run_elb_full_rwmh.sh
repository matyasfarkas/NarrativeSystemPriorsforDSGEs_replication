#!/bin/sh
# 2026-11-12: ELB then E+I on 1966Q1-2025Q4 (run_elb_full_rwmh.jl), 4 chains each in turn, 20k adapt + 200k kept, thin 50.
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 EF_JOB=run EF_ADAPT=20000 EF_KEEP=200000 EF_THIN=50
for s in elb ei; do
  for c in 1 2 3 4; do EF_SPEC=$s EF_CHAIN=$c EF_SEED=$((20261120+c)) julia --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G run_elb_full_rwmh.jl > logs_elb_full/${s}_c$c.log 2>&1 & done; wait
done
echo "==ELB FULL ALL DONE==" > logs_elb_full/all.done
