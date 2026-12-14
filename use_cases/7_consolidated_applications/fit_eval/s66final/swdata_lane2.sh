#!/bin/sh
# Lane 2 (2026-10-27, SW07 data rebuild): HF 1966Q1-2025Q4, VIX mode-4 from the new HF mode (+ point file), HF 1966Q1-2004Q4,
# VIX 2004 by importance sampling of the HF 2004 draws, IRF 1966Q1-2004Q4.
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
col $H Smets_Wouters_2007_45_me_ext66t_f66 hf66 "$U/$H/Smets_Wouters_2007_45_me_ext66t_f66/Output/Smets_Wouters_2007_45_me_ext66t_f66_mode.mat" && {
  W="$U/$H/Smets_Wouters_2007_45_vix_ext66_warm"
  [ -f "${W}_olddata.mat" ] || cp "$W.mat" "${W}_olddata.mat"
  [ -f "$U/$H/vix66_mc4_KEEP_mode_olddata.mat" ] || cp "$U/$H/vix66_mc4_KEEP_mode.mat" "$U/$H/vix66_mc4_KEEP_mode_olddata.mat"
  [ -f "$P/$A/point_vix66.csv" ] || { [ -f "$P/point_vix66.csv" ] && mv "$P/point_vix66.csv" "$P/$A/"; }
  run vix66_m "a=load('$U/$H/Smets_Wouters_2007_45_me_ext66t_f66/Output/Smets_Wouters_2007_45_me_ext66t_f66_mode.mat'); b=load('${W}_olddata.mat'); assert(isequal(cellstr(a.parameter_names),cellstr(b.parameter_names))); fprintf('[vix] warm start = new HF mode, fval %.4f\n',a.fval); copyfile('$U/$H/Smets_Wouters_2007_45_me_ext66t_f66/Output/Smets_Wouters_2007_45_me_ext66t_f66_mode.mat','$W.mat'); cd('$U/$H'); run_vix66(4)"
  run vix66_pt "point_from_matfile('$U/$H/vix66_mc4_KEEP_mode.mat','vix66')"; }
col $H Smets_Wouters_2007_45_me_ext66t_p04 hf "$U/$H/Smets_Wouters_2007_45_me_ext66t_p04/Output/Smets_Wouters_2007_45_me_ext66t_p04_mode.mat" && {
  [ -f "$P/$A/draws_vix_is.csv" ] || { [ -f "$P/draws_vix_is.csv" ] && mv "$P/draws_vix_is.csv" "$P/$A/"; }
  [ -f "$U/$H/$A/logSPpriorval_vix_p04.mat" ] || { [ -f "$U/$H/logSPpriorval_vix_p04.mat" ] && mv "$U/$H/logSPpriorval_vix_p04.mat" "$U/$H/$A/"; }
  run vixis "predlik_vix_weights(3000)"; }
col $I Smets_Wouters_2007_45_irf_s66t_p04 irf "$U/$I/Smets_Wouters_2007_45_irf_s66t_p04/Output/Smets_Wouters_2007_45_irf_s66t_p04_mode.mat"
touch "$L/lane2.done"
