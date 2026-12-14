#!/bin/sh
# Lane 1 (2026-10-27, SW07 data rebuild): S/D 1966 (adopted spec A/mpd tau .02, two starts: published SW07 mode, current
# S/D mode), then Updated 1966Q1-2025Q4, Updated 1966Q1-2004Q4, Shadow 1966Q1-2025Q4.
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
SDOLD="$SD/sdcur_mode.mat"   # = sd66_mpd_A_tau0.02_upd/sd66_file_sw07_updated_s66r_f66_mode_Ampd_mode.mat (current S/D mode), copied so the run tag is file_sdcur_Ampd
run sd66sw_publ "cd('$SD'); run_sd66('file','$U/1_irf_matching/SW07 Baseline/Smets_Wouters_2007_45_mode.mat',0.02,'A',true)"
run sd66sw_cur  "cd('$SD'); run_sd66('file','$SDOLD',0.02,'A',true)"
col $X sw07_updated_s66r_f66 upd66 "$U/$X/sw07_updated_s66r_f66/Output/sw07_updated_s66r_f66_mode.mat"
col $X sw07_updated_s66r_p04 upd "$U/$X/sw07_updated_s66r_p04/Output/sw07_updated_s66r_p04_mode.mat"
col $X sw07_shadow_est_mc6_f66 shadow66 "$U/$X/sw07_shadow_est_mc6_f66/Output/sw07_shadow_est_mc6_f66_mode.mat"
touch "$L/lane1.done"
