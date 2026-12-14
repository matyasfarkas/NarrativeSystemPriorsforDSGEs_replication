# 2026-11-12: common-sample version of elb_em_paths_s66.jl. Smoothed monetary-policy shock (standard-deviation units)
# on 1966Q1-2025Q4 data (2020Q1-Q3 missing, presample 4) at 500 posterior draws each of Updated, ELB and E+I, all
# estimated on 1966-2025 (ELB: output_elb_full_ext; E+I: output_ei_full). ELB window 2009Q1-2015Q4 = cols 173:200.
# Also the smoother standard deviation of the shock in the window at the ELB posterior mean (plug-in check).
# Output: elb_em_paths_common.csv, elb_em_summary_common.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, Printf, DelimitedFiles, Random, Distributions
const E = ELBNSPHMC
const U = normpath(joinpath(@__DIR__, ".."))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(elb_indices = collect(173:200), presample_periods = 4, kernel = :onesided, elb_scale = 0.05)
model = load_sw07_model()
function em_path(th)
    p = E._select_combine(cfg)(th); E.is_determinate(model, p) || return nothing
    r = E.differentiable_kalman_smoother_missing(model, dobs, p; config = cfg)
    em = findfirst(==(:em), r.shocks_axis)
    return vec(r.smoothed_shocks[em, :])
end
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
B = E.PACKAGE_ROOT
jl(dir) = reduce(vcat, [Float64.(readdlm(joinpath(dir, f), ',', skipstart = 1)[:, 1:36]) for f in filter(f -> startswith(f, "draws_seed"), readdir(dir))])
sets = (("Updated", Float64.(readdlm(joinpath(S, "draws_upd66_10k.csv"), ',', skipstart = 1))),
        ("ELB", jl(joinpath(B, "output_elb_full_ext"))), ("E+I", jl(joinpath(B, "output_ei_full"))))
win = 173:200; plot = 165:216; rng = MersenneTwister(1)
open(joinpath(@__DIR__, "elb_em_paths_common.csv"), "w") do io; println(io, "spec,t,p05,p16,p50,p84,p95"); end
open(joinpath(@__DIR__, "elb_em_summary_common.csv"), "w") do io; println(io, "spec,ndraws,mean_em_win,p05,p95,neg_quarters_median"); end
for (lab, D) in sets
    P = Vector{Vector{Float64}}()
    for i in sort(randperm(rng, size(D, 1))[1:500]); e = em_path(D[i, :]); e === nothing || push!(P, e); end
    M = reduce(hcat, P); mw = vec(mean(M[win, :]; dims = 1)); negq = [count(<(0), M[win, j]) for j in 1:size(M, 2)]
    open(joinpath(@__DIR__, "elb_em_summary_common.csv"), "a") do io
        @printf(io, "%s,%d,%.4f,%.4f,%.4f,%.1f\n", lab, size(M, 2), mean(mw), quantile(mw, .05), quantile(mw, .95), median(negq))
    end
    open(joinpath(@__DIR__, "elb_em_paths_common.csv"), "a") do io
        for t in plot; q = quantile(M[t, :], [.05, .16, .5, .84, .95]); @printf(io, "%s,%d,%s\n", lab, t, join(round.(q; digits = 5), ",")); end
    end
    @printf("%s: %d draws, mean em 2009-15 %.3f [%.3f, %.3f], median # negative quarters %.1f of 28\n", lab, size(M, 2), mean(mw), quantile(mw, .05), quantile(mw, .95), median(negq))
end
# plug-in check at the ELB posterior mean: smoother sd of em in the window
th = vec(mean(sets[2][2]; dims = 1)); p = E._select_combine(cfg)(th)
A, Bm, C, dd, obs, sv, sh, opts, si = E._solution_matrices_missing(model, p, dobs, cfg)
P0 = E._initial_covariance(model, p, A, Bm, cfg, opts, si)
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl"))
draws, _, _ = E.simulation_smoother_draws(Float64.(A), Float64.(Bm), Float64.(C), Float64.(P0), Float64.(dd), 200, MersenneTwister(7))
emi = findfirst(==(:em), sh); sdw = [std(draws[emi, t, :]) for t in win]
r = E.differentiable_kalman_smoother_missing(model, dobs, p; config = cfg)
plug = E.elb_nsp_logprior(r, cfg)
lk = [sum(logcdf.(Normal(), draws[emi, win, j] ./ 0.05)) for j in 1:200]
mx = maximum(lk); exact = mx + log(mean(exp.(lk .- mx)))
@printf("ELB mean: smoother sd of em in 2009-15 median %.3f [min %.3f max %.3f]; log kernel plug-in %.3f, exact (M=200) %.3f\n", median(sdw), minimum(sdw), maximum(sdw), plug, exact)
println("==ELB EM COMMON DONE==")
