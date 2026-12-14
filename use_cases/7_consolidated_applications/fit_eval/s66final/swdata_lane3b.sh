#!/bin/sh
# Lane 3b (2026-10-28 20:10): replaces swdata_lane3.sh (its shell stopped; its r* f66 round-1 MATLAB keeps running). Waits for
# that MATLAB, marks rstar66_m1b done if its log has the "==P04 MH== ... (mh6)" end line and no error, finishes the r* f66
# column, then waits for lane 7 (r* p04) and touches lane3.done (lanes 4 and 6 wait for it).
. "$(cd "$(dirname "$0")" && pwd)/swdata_lib.sh"
wait_for "maca64/MATLAB.*sw07_tvprstar_est_s66t_f66"
if [ ! -f "$L/rstar66_m1b.done" ] && grep -q "==P04 MH== sw07_tvprstar_est_s66t_f66 (mh6)" "$L/rstar66_m1b.log" && ! grep -q "^Error\|^{Error" "$L/rstar66_m1b.log"; then touch "$L/rstar66_m1b.done"; echo "[lane3b] rstar66_m1b marked done"; fi
[ -f "$L/rstar66_m1b.done" ] || { echo "[lane3b] r* f66 round 1 did not finish cleanly; stopping"; exit 1; }
col $X sw07_tvprstar_est_s66t_f66 rstar66 "$U/$X/sw07_tvprstar_est_s66t_f66/Output/sw07_tvprstar_est_s66t_f66_mode.mat" 100000 || exit 1
until [ -f "$L/lane7.done" ]; do sleep 300; done
touch "$L/lane3.done"; echo "[lane3b] done $(date)"
