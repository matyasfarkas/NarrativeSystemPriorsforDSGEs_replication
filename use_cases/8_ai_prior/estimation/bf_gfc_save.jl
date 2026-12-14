# bf_gfc_save.jl (2026-11-19, replication helper): runs bf_gfc.jl unchanged and saves its result, log E_{post Upd}[S/W]
# (the AI-G log-MDD increment over Updated, printed as "log E_postUpd[S/W] = 0.223" in the November run, console only),
# to bf_gfc_logESW.csv in this folder. 6_extended_elb/assemble_table2_mdd.m reads that file for the AI-G entry of Table 2.
# Run from 6_extended_elb/:  julia --project=julia_hmc/ELBNSPHMC --heap-size-hint=3G ../8_ai_prior/estimation/bf_gfc_save.jl
# Needs the Updated draws fit_eval/s66final/p6_2026-10-30/stageC/draws_upd66_10k.csv (produced by the Updated column).
include(joinpath(@__DIR__, "bf_gfc.jl"))
open(joinpath(@__DIR__, "bf_gfc_logESW.csv"), "w") do io
    println(io, "logESW,n_updated_draws,M_smoother,mean_logS,mean_logW")
    println(io, join((lse(r) - log(length(r)), length(r), 200, mean(lS), mean(lW)), ","))
end
println("[bf_gfc_save] wrote ", joinpath(@__DIR__, "bf_gfc_logESW.csv"))
