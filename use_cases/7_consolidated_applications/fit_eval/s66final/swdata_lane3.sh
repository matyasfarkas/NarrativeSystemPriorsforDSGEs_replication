#!/bin/sh
# Lane 3 (2026-10-27, SW07 data rebuild): IRF 1966Q1-2025Q4, r* 1966Q1-2025Q4 (round 2 = 4 x 100k, as on 2026-10-23),
# r* 1966Q1-2004Q4 (4 x 100k). IRF start = the round-1 repair mode (_nh1, cprobp .85, crpi 1.33), not the Output mode: that one is the
# cprobp = cprobw = .95 corner no chain reached (2026-10-23); the paper uses the agreeing-chain mean.
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
col $I Smets_Wouters_2007_45_irf_s66t_f66 irf66 "$U/$I/Smets_Wouters_2007_45_irf_s66t_f66_nh1_mode.mat"
col $X sw07_tvprstar_est_s66t_f66 rstar66 "$U/$X/sw07_tvprstar_est_s66t_f66/Output/sw07_tvprstar_est_s66t_f66_mode.mat" 100000
col $X sw07_tvprstar_est_s66t_p04 rstar "$U/$X/sw07_tvprstar_est_s66t_p04/Output/sw07_tvprstar_est_s66t_p04_mode.mat" 100000
touch "$L/lane3.done"
