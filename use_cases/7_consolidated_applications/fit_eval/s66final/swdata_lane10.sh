#!/bin/sh
# Lanes 10/11/12 (2026-10-30 audit): round 3 of one Dynare column. Usage: swdata_lane10.sh <tag> (irf66 | rstar66 | rstar).
# 4 x N RWMH with the pooled covariance of the round-2 draws (p04_estimate 'jcov3', start = round-2 mode <mod>_nh2_mode
# copied to <mod>_r3_mode by p04_estimate), harvest, mode_repair from the best round-3 draw + f66_check pick against the
# round-2 mode, chain summaries of rounds 2 and 3. Needs swdata_round3_prep.sh. Writes sw_logs/<tag>_col3.done.
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
[ -f "$L/round3_prep.done" ] || { echo "[lane10] run swdata_round3_prep.sh first"; exit 1; }
case "$1" in
  irf66)   F=$I; M=Smets_Wouters_2007_45_irf_s66t_f66; N=1500000; JS=0.2 ;;
  rstar66) F=$X; M=sw07_tvprstar_est_s66t_f66; N=200000; JS=0.04 ;;
  rstar)   F=$X; M=sw07_tvprstar_est_s66t_p04; N=200000; JS=0.255 ;;
  *) echo "unknown tag $1"; exit 1 ;;
esac
T=$1; R2="$P/r2_2026-10-29"
run ${T}_m3 "p04_estimate('$F','$M','$R2/draws_${T}_10k.csv',$N,4,$JS,'jcov3')" || exit 1
grep -q "==P04 MH== $M (jcov) draws=$N blocks=4" "$L/${T}_m3.log" || { echo "[lane10] $T: no round-3 MH end line"; exit 1; }
run ${T}_h3 "predlik_dynare_draws('$F','$M','$T')" || exit 1
run ${T}_r3 "mode_repair('$F','$M','${M}_nh2_mode','$F','$M','metropolis','nrep3','$E'); f66_check('$F','$M','${M}_nh2_mode','pick'); chain_summary(fullfile('$U','$F'),'$M','metropolis_r2'); chain_summary(fullfile('$U','$F'),'$M')" || exit 1
grep -q "==F66 PICK==" "$L/${T}_r3.log" || { echo "[lane10] $T: no pick line"; exit 1; }
touch "$L/${T}_col3.done"; echo "[lane10] $T done $(date)"
