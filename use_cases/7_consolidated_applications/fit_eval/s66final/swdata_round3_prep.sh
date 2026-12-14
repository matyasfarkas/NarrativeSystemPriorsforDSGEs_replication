#!/bin/sh
# Round-3 preparation (2026-10-30 audit, output/audit_sw_2026_10_30.csv; user: "verify overnight the estimations and if
# something is wrong ... rerun it"). Run ONCE before swdata_lane10/11/12.sh and 6_extended_elb/run_rwmh_sw3_s66.sh.
# Keeps every round-2 artifact: the metropolis folders -> metropolis_r2, the Output modes -> <mod>_nh2_mode.mat (round-3
# start and f66_check reference), and the s66final files the reruns and lane 4b overwrite -> s66final/r2_2026-10-29/
# (copies; point_*_mean.csv moved, because point_mean_from_draws.m refuses to overwrite). Refuses to run twice.
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
R2="$P/r2_2026-10-29"
[ -f "$L/round3_prep.done" ] && { echo "[prep] already done"; exit 0; }
mkdir -p "$R2" || exit 1
for f in draws_irf66_10k.csv draws_rstar66_10k.csv draws_rstar_10k.csv draws_ei04sw_10k.csv draws_elbsw_10k.csv \
         rhat_irf66.csv rhat_rstar66.csv rhat_rstar.csv point_irf66_mode.csv point_rstar66_mode.csv point_rstar_mode.csv \
         fit_eval_sw_nobs156.csv fit_eval_sw_nobs216.csv fit_eval_sw_nobs240.csv supply_shares_sw66.csv bridge_table_cm_sw.csv \
         bridge_table_in_sw.csv predlik_sw236a_score.csv predlik_sw216a_score.csv predlik_sw236a_long.csv predlik_sw216a_long.csv \
         predlik_sw236rstar_score.csv predlik_sw216rstar_score.csv predlik_sw236rstar_long.csv predlik_sw216rstar_long.csv; do
  cp -p "$P/$f" "$R2/" || exit 1
done
mv "$P/point_irf66_mean.csv" "$P/point_elbsw_mean.csv" "$R2/" || exit 1
O="$U/7_consolidated_applications/output"
cp -p "$O/table_sw_cells.csv" "$R2/" && cp -p "$O/sw/"* "$R2/" || exit 1
for fm in "$I Smets_Wouters_2007_45_irf_s66t_f66" "$X sw07_tvprstar_est_s66t_f66" "$X sw07_tvprstar_est_s66t_p04"; do
  set -- $fm; F=$1; M=$2
  [ -d "$U/$F/$M/metropolis_r2" ] && { echo "[prep] $M/metropolis_r2 exists; stop"; exit 1; }
  mv "$U/$F/$M/metropolis" "$U/$F/$M/metropolis_r2" || exit 1
  cp "$U/$F/$M/Output/${M}_mode.mat" "$U/$F/${M}_nh2_mode.mat" || exit 1
  echo "[prep] $M: metropolis -> metropolis_r2, Output mode -> ${M}_nh2_mode.mat"
done
touch "$L/round3_prep.done"; echo "[prep] done $(date)"
