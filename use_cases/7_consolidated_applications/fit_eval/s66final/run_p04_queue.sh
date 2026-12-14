#!/bin/sh
# 2026-10-20: 1966Q1-2004Q4 posteriors of the columns that the 2004Q4 forecast origin can score, then the WCC h-step
# predictive likelihood (predlik_wcc.m). One MATLAB at a time; a done-marker per stage; logs in p04_logs/.
#   Dynare RWMH (p04_estimate.m: mode-6 + mode-4 on nobs=156, 2x2000 scale pilot, 4 chains): Published, Updated, IRF,
#   HF (4 x 250,000) and r* (4 x 50,000, ~45 ms per draw); VIX by importance sampling of HF draws
#   (predlik_vix_weights.m); E+I (inflation-IRF part) from the Julia chains of run_rwmh_ei_2004_s66.sh.
#   Shadow, ELB and S/D equal Updated at this origin (no data or kernel window before 2005; ledger 2026-10-20).
FE="$(cd "$(dirname "$0")/.." && pwd)"; . "$FE/../../../config.env"
P="$FE/s66final"; L="$P/p04_logs"; mkdir -p "$L"; ML="$MATLAB_BIN"
U="$(cd "$FE/../.." && pwd)"
run() { # tag matlab-command
  [ -f "$L/$1.done" ] && return 0
  cd "$FE" && $ML -singleCompThread -nodisplay -nosplash -batch "addpath('$FE/../scripts'); $2" > "$L/$1.log" 2>&1 && touch "$L/$1.done"
}
run publ  "p04_estimate('6_extended_elb','sw07_published_mc6_p04','sw07_published_mc6/Output/sw07_published_mc6_mode',250000,4,0.3)"
run upd   "p04_estimate('6_extended_elb','sw07_updated_s66r_p04','upd66r_old_mc4_mode',250000,4,0.3)"
run irf   "p04_estimate('1_irf_matching/step2_estimate_sw07_with_irf_prior','Smets_Wouters_2007_45_irf_s66t_p04','irf66t_cold_mc4_mode',250000,4,0.3)"
run hf    "p04_estimate('2_hf_mp_instruments/estimation','Smets_Wouters_2007_45_me_ext66t_p04','hf66t_warm_mc4_mode',250000,4,0.3)"
run rstar "p04_estimate('6_extended_elb','sw07_tvprstar_est_s66t_p04','rstar66t_mc6_mode',50000,4,0.3)"
run harvest "predlik_dynare_draws('6_extended_elb','sw07_published_mc6_p04','publ'); predlik_dynare_draws('6_extended_elb','sw07_updated_s66r_p04','upd'); predlik_dynare_draws('1_irf_matching/step2_estimate_sw07_with_irf_prior','Smets_Wouters_2007_45_irf_s66t_p04','irf'); predlik_dynare_draws('2_hf_mp_instruments/estimation','Smets_Wouters_2007_45_me_ext66t_p04','hf'); predlik_dynare_draws('6_extended_elb','sw07_tvprstar_est_s66t_p04','rstar')"
run vix   "predlik_vix_weights(1000)"
until [ -f "$U/6_extended_elb/ei2004_rwmh.done" ]; do sleep 60; done
run julia "predlik_julia_draws('6_extended_elb/julia_hmc/ELBNSPHMC/output_ei_irfonly_2004_rwmh_s66_c%d',4,'ei04'); predlik_volcker_draws"
M="$P/manifest_predlik_p04.csv"
{ echo "column,kind,path"
  for c in publ upd irf hf rstar; do echo "${c}_mode,point,$P/point_${c}_mode.csv"; echo "$c,draws,$P/draws_${c}_10k.csv"; done
  echo "vix,draws,$P/draws_vix_is.csv"; echo "ei04,draws,$P/draws_ei04_10k.csv"
  echo "volckerbk_mean,point,$P/point_volckerbk_mean.csv"; echo "volckerbk,draws,$P/draws_volckerbk_10k.csv"; } > "$M"
run predlik "predlik_wcc('$M','p04')"
touch "$P/p04_queue.done"
