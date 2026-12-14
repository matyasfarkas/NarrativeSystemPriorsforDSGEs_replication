#!/bin/sh
# run_julia_postprocessing.sh (replication launcher, 2026-11-19). The Julia postprocessing behind Table 2, the Sec. 4
# text, the figure inputs and App. C/D, in the order of the November runs. The scripts themselves are unchanged; the
# ENV settings below are the ones the paper's numbers need (from the logs and replication_inventory_2026-11-19.md).
# Run after all chains exist (Dynare draw files in fit_eval/s66final and stageC; Julia output_elb_full_ext, output_ei_full,
# output_sd_pm, output_sd_plugin, output_sd_pt, output_ai_gfc). Logs go to logs_replication/<step>.log; the scripts
# overwrite their output CSVs in place (compare with git diff). Steps that print their result only are marked (console).
# Usage: sh run_julia_postprocessing.sh [step ...]   (no argument = all steps in order; e.g. "sh ... mdd switch")
cd "$(dirname "$0")" || exit 1
. ../../config.env
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir -p logs_replication
JP="--project=julia_hmc/ELBNSPHMC --heap-size-hint=3G"   # Julia call convention of the November runs, from 6_extended_elb/
want() { [ -z "$STEPS" ] || case " $STEPS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
STEPS="$*"

# R-hat of the ELB (_ext) and E+I chains, table note: ELB 1.08 / 1.02 (computed in Nov. by a deleted rh.jl; this is the
# in-repo equivalent), E+I 1.006 (console)
want rhat_elb && ES_SPECS=elb,ei ES_TAG_ELB=_ext "$JULIA_BIN" $JP elb_full_summary.jl > logs_replication/rhat_elb_ei.log 2>&1
# split R-hat of the S/D per-draw-W chains (ledger 1.018 cmaw / share 1.0003) and of the AI-G chains (console)
want rhat_pt && ( cd julia_hmc/ELBNSPHMC/output_sd_pt && "$JULIA_BIN" --project=.. ../../../rhat_pt.jl ) > logs_replication/rhat_sd_pt.log 2>&1
want rhat_pt && ( cd julia_hmc/ELBNSPHMC/output_ai_gfc && "$JULIA_BIN" --project=.. ../../../rhat_pt.jl ) > logs_replication/rhat_ai_gfc.log 2>&1
# fig:sd_share grey density and the Updated "57 percent (43-77)": shares_updated_draws.csv
want shares && "$JULIA_BIN" $JP shares_updated_draws.jl > logs_replication/shares_updated_draws.log 2>&1
# fig:elb_smoothed_em input and "1 of 28 vs 16": elb_em_paths_common.csv, elb_em_summary_common.csv
want empaths && "$JULIA_BIN" $JP elb_em_paths_common.jl > logs_replication/em_paths_common.log 2>&1
# Table 2 parameter rows and supply share: table_means_v3.csv. TC_ELBDIR MUST be output_elb_full_ext (the script
# default output_elb_full is the earlier 200k ELB run). Its Volcker/Shadow columns are skipped when their inputs are absent.
want table && TC_ELBDIR=output_elb_full_ext "$JULIA_BIN" $JP table_means_v3.jl > logs_replication/table_means_v3.log 2>&1
# Log MDD of Updated, ELB, E+I and S/D under the Julia prior (mdd_s66_*.csv), as in the November runs:
#   (a) upd, elb, ei with the provisional 5,000-draw log Z of the E+I kernel (logs_sd_pt/mdd_uee.log)
#   (b) sd on its own (logs_sd_pt/mdd_sd.log)
#   (c) the final 50,000-draw log Z only (logs_sd_pt/mdd_z50k.log); assemble_table2_mdd.m applies the difference.
#   (Alternative: MDD_NZ=50000 in (a) gives the final E+I value directly; then call assemble_table2_mdd with a log
#    folder whose mdd_uee.log and mdd_z50k.log carry the same log Z.)
want mdd && MDD_COLS=upd,elb,ei "$JULIA_BIN" $JP compute_mdd.jl > logs_replication/mdd_uee.log 2>&1
want mdd && MDD_COLS=sd "$JULIA_BIN" $JP compute_mdd.jl > logs_replication/mdd_sd.log 2>&1
want mdd && MDD_COLS=ei MDD_ZONLY=1 MDD_NZ=50000 "$JULIA_BIN" $JP compute_mdd.jl > logs_replication/mdd_z50k.log 2>&1
# draws + log Julia prior for the prior switch (mdd_prior_switch_{upd,elb,ei,sd}.csv)
want switch && "$JULIA_BIN" $JP mdd_prior_switch_export.jl > logs_replication/mdd_prior_switch_export.log 2>&1
# App. C: normalize-once vs per-draw posterior (compare_sd_pm_pt.csv; log W summary to the console)
want compare && "$JULIA_BIN" $JP compare_sd_pm_pt.jl > logs_replication/compare_sd_pm_pt.log 2>&1
# AI-G column: ai_postprocess.csv, mdd_s66_ai.csv, mdd_prior_switch_ai.csv (logs_ai/post_full.log)
want ai && "$JULIA_BIN" $JP ai_postprocess.jl > logs_replication/ai_post_full.log 2>&1
# AI-V text and tab:ai_validation: smoothed shock 2.5 / 1.4 sd, positive in every draw (console); AI-G pre-check (console)
want ai && "$JULIA_BIN" $JP ../8_ai_prior/estimation/precheck_ai.jl > logs_replication/precheck_ai.log 2>&1
want ai && "$JULIA_BIN" $JP ../8_ai_prior/estimation/precheck_gfc.jl > logs_replication/precheck_gfc.log 2>&1
# AI-G log MDD increment log E_Upd[S/W] (0.223 in Nov.); bf_gfc_save.jl runs bf_gfc.jl and stores it for
# assemble_table2_mdd.m in 8_ai_prior/estimation/bf_gfc_logESW.csv
want ai && "$JULIA_BIN" $JP ../8_ai_prior/estimation/bf_gfc_save.jl > logs_replication/bf_gfc.log 2>&1
# Two-mode footnote, "0.4 on data through 2025" (logs_volcker_episode/twomode_postfit.log; needs 1_irf_matching/twomode)
want twomode && "$JULIA_BIN" $JP twomode_postfit.jl > logs_replication/twomode_postfit.log 2>&1

# Not run by default (provenance only):
#   compute_elb2019_mpirf.jl  wrote elb2019_mpirf.mat (the E+I target, July 2026) from an older Updated vector; it would
#                             overwrite the shipped target (see README, Known issues).
#   ../8_ai_prior/elicitation/aggregate.jl  tally of the AI answers (narratives_all.csv); needs JSON3, which is not in
#                             the ELBNSPHMC environment, e.g.  julia --project=@aiprior -e 'using Pkg; Pkg.add("JSON3")'
#                             then  julia --project=@aiprior ../8_ai_prior/elicitation/aggregate.jl
echo "==JULIA POSTPROCESSING DONE==" > logs_replication/julia_postprocessing.done
