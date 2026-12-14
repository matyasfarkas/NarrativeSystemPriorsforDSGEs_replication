#!/bin/sh
# Lane 2b (2026-10-27 22:20, user: "always keep the CPU busy"): replaces swdata_lane2.sh (its shell stopped; the VIX mode-4
# MATLAB it started keeps running). Waits for that MATLAB, marks vix66_m done if the KEEP mode was written after the start and
# the log has no error, then: VIX point, HF 1966-2004, VIX importance sampling. IRF 1966-2004 moved to swdata_lane5.sh;
# lane2.done is touched only when that column is done too (lane 4 needs it).
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
wait_for "maca64/MATLAB.*run_vix66"
K="$U/$H/vix66_mc4_KEEP_mode.mat"
if [ ! -f "$L/vix66_m.done" ] && [ "$K" -nt "$L/vix66_m.log" -o "$K" -nt "$L/hf66_col.done" ] && ! grep -q "^Error\|^{Error" "$L/vix66_m.log"; then touch "$L/vix66_m.done"; echo "[lane2b] vix66_m marked done"; fi
[ -f "$L/vix66_m.done" ] || run vix66_m "cd('$U/$H'); run_vix66(4)" || exit 1
run vix66_pt "point_from_matfile('$U/$H/vix66_mc4_KEEP_mode.mat','vix66')"
col $H Smets_Wouters_2007_45_me_ext66t_p04 hf "$U/$H/Smets_Wouters_2007_45_me_ext66t_p04/Output/Smets_Wouters_2007_45_me_ext66t_p04_mode.mat" && {
  [ -f "$P/$A/draws_vix_is.csv" ] || { [ -f "$P/draws_vix_is.csv" ] && mv "$P/draws_vix_is.csv" "$P/$A/"; }
  [ -f "$U/$H/$A/logSPpriorval_vix_p04.mat" ] || { [ -f "$U/$H/logSPpriorval_vix_p04.mat" ] && mv "$U/$H/logSPpriorval_vix_p04.mat" "$U/$H/$A/"; }
  run vixis "predlik_vix_weights(3000)"; }
until [ -f "$L/irf_col.done" ]; do sleep 300; done
touch "$L/lane2.done"
