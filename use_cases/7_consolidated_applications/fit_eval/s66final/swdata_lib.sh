# swdata_lib.sh (2026-10-27): re-estimation of every extended-data column after the SW07 data rebuild
# (6_extended_elb/build_sw07_dataset_2026_10_27.m, patch_sw07_data_2026_10_27.m; user: "replace the data everywhere and
# reestimate all specifications again, starting from the current mode as guess"). Copy of newhrs_lib.sh (2026-10-23) with:
# logs/markers in s66final/sw_logs/; old run files archived to <folder>/olddata_2026-10-27/ (the current mode kept as
# <mod>_olddata_mode.mat = start of the csminwel runs); the old s66final draws/point files of the column moved to
# s66final/olddata_2026-10-27/. Sourced by swdata_lane{1,2,3}.sh (3 MATLAB at a time). Per column (col): archive; two
# csminwel starts (newhrs_start.m: published SW07 mode, current mode) and keep the better; 4 x 300k RWMH from the Hessian
# ('mh', fallback 'mh6'); harvest; mode_repair from the best draw + pick; 4 x N2 RWMH with the round-1 draws' covariance
# ('jcov2'); harvest; mode_repair + pick; chain summaries. Steps with a .done marker are skipped.
FE="$(cd "$(dirname "$0")/.." && pwd)"; . "$FE/../../../config.env"
P="$FE/s66final"; L="$P/sw_logs"; ML="$MATLAB_BIN"
U="$(cd "$FE/../.." && pwd)"
A="olddata_2026-10-27"
mkdir -p "$L" "$P/$A"
run() { [ -f "$L/$1.done" ] && return 0
  cd "$FE" && $ML -singleCompThread -nodisplay -nosplash -batch "addpath('$FE/../scripts'); addpath('$FE'); $2" > "$L/$1.log" 2>&1 && touch "$L/$1.done"; }
E="-DMH=0 -DNB=1 -DJS=0.2"
arch() { # folder mod current-mode-file tag: move the old run files of MOD aside, keep the current mode as <mod>_olddata_mode.mat
  [ -f "$L/arch_$2.done" ] && return 0
  d="$U/$1/$A"; mkdir -p "$d"
  cp "$3" "$d/$2_olddata_mode_source.mat" || return 1
  for f in "$U/$1/$2"_*.mat; do [ -f "$f" ] && mv "$f" "$d/"; done
  for m in "$U/$1/$2"/metropolis*; do [ -d "$m" ] && mv "$m" "$d/$(basename "$m")_$2"; done
  for f in "$P/draws_$4_10k.csv" "$P/draws_$4_r1.csv" "$P/point_$4_mode.csv"; do [ -f "$f" ] && mv "$f" "$P/$A/"; done
  cp "$d/$2_olddata_mode_source.mat" "$U/$1/$2_olddata_mode.mat" && touch "$L/arch_$2.done"; }
col() { # folder mod tag current-mode-file [round-2 draws per chain, default 1000000]
  F=$1; M=$2; T=$3; N2=${5:-1000000}
  arch "$F" "$M" "$4" "$T" || return 1
  run ${T}_s "newhrs_start('$F','$M','${M}_olddata_mode','$E')" || return 1
  [ -f "$L/${T}_m1b.done" ] || ! grep -q "==P04 MH== $M (mh6)" "$L/${T}_m1b.log" 2>/dev/null || touch "$L/${T}_m1b.done"
  [ -f "$L/${T}_m1b.done" ] || run ${T}_m1 "p04_estimate('$F','$M','',300000,4,0.2,'mh')" || run ${T}_m1b "p04_estimate('$F','$M','',300000,4,0.2,'mh6')" || return 1
  run ${T}_h1 "predlik_dynare_draws('$F','$M','$T')" || return 1
  run ${T}_r1 "mode_repair('$F','$M','${M}_nh0_mode','$F','$M','metropolis','nrep1','$E'); f66_check('$F','$M','${M}_nh0_mode','pick'); copyfile(fullfile('$U','$F','$M','Output','${M}_mode.mat'), fullfile('$U','$F','${M}_nh1_mode.mat'))" || return 1
  [ -d "$U/$F/$M/metropolis_r1" ] || [ ! -d "$U/$F/$M/metropolis" ] || mv "$U/$F/$M/metropolis" "$U/$F/$M/metropolis_r1"
  [ -f "$P/draws_${T}_r1.csv" ] || cp "$P/draws_${T}_10k.csv" "$P/draws_${T}_r1.csv"
  run ${T}_m2 "p04_estimate('$F','$M','$P/draws_${T}_r1.csv',$N2,4,0.2,'jcov2')" || return 1
  run ${T}_h2 "predlik_dynare_draws('$F','$M','$T')" || return 1
  run ${T}_r2 "mode_repair('$F','$M','${M}_nh1_mode','$F','$M','metropolis','nrep2','$E'); f66_check('$F','$M','${M}_nh1_mode','pick'); if exist(fullfile('$U','$F','$M','metropolis_r1'),'dir'), chain_summary(fullfile('$U','$F'),'$M','metropolis_r1'); end; chain_summary(fullfile('$U','$F'),'$M')" || return 1
  touch "$L/${T}_col.done"; }
wait_for() { while pgrep -f "$1" > /dev/null; do sleep 60; done; }
X=6_extended_elb; H=2_hf_mp_instruments/estimation; I=1_irf_matching/step2_estimate_sw07_with_irf_prior
SD="$U/3_narrative_restrictions/post_pandemic/postcovid_supplydemand/sd66"
