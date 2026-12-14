# 2026-11-18: pre-check of the OpenAI-modal narrative (risk-premium + investment-specific share of output growth,
# 2007Q4-2009Q2, t = 168:174) on 200 Updated draws.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl"))
const U = normpath(joinpath(@__DIR__, "..", ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
Uraw = readdlm(joinpath(S, "draws_upd66_10k.csv"), ','); hdr = String.(Uraw[1, :])
Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
rng = MersenneTwister(11); out = []; Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ai_narrative.jl")); WIN = 168:174
for i in round.(Int, range(1, size(Ud, 1); length = 200))
    par = E._select_combine(cfg)(Ud[i, :])
    A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
    P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
    res = E._kalman_filter_smoother_missing(A, B, C, P0, dd, cfg.presample_periods)
    ip = findfirst(==(:dy), sv); ni = [findfirst(==(s), sh) for s in (:eb, :eqs)]; oi = [findfirst(==(s), sh) for s in (:ea, :eg, :em, :epinf, :ew)]
    dr, _, _ = E.simulation_smoother_draws(Float64.(A), Float64.(B), Float64.(C), Float64.(P0), Float64.(dd), 50, rng)
    push!(out, (E.ai_share(A, B, res[3], ip, ni, oi, WIN, false), mean([E.ai_share(A, B, view(dr, :, :, j), ip, ni, oi, WIN, false) for j in 1:50])))
end
M = reduce(hcat, [collect(o) for o in out])'
for (k, lab) in enumerate(("share at smoothed", "share, smoother mean"))
    @printf("%-22s mean %8.3f  p05 %8.3f  p50 %8.3f  p95 %8.3f\n", lab, mean(M[:, k]), quantile(M[:, k], 0.05), median(M[:, k]), quantile(M[:, k], 0.95))
end
