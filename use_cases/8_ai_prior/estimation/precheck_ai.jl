# 2026-11-18: pre-check of the imposed AI narrative (monetary-policy shock positive in 1979Q4 and 1980Q1, t = 56, 57)
# on 200 Updated draws: smoothed shock (standard-normal units) and simulation-smoother draws (M = 50) at each draw.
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
rng = MersenneTwister(11); T = (56, 57); out = []
for i in round.(Int, range(1, size(Ud, 1); length = 200))
    par = E._select_combine(cfg)(Ud[i, :])
    A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
    P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
    res = E._kalman_filter_smoother_missing(A, B, C, P0, dd, cfg.presample_periods)
    im = findfirst(==(:em), sh); e = res[3][im, collect(T)]
    dr, _, _ = E.simulation_smoother_draws(Float64.(A), Float64.(B), Float64.(C), Float64.(P0), Float64.(dd), 50, rng)
    ed = dr[im, collect(T), :]
    lk = [sum(logcdf(Normal(), ed[k, j] / 0.05) for k in 1:2) for j in 1:50]
    push!(out, (e[1], e[2], mean(ed[1, :] .> 0), mean(ed[2, :] .> 0), maximum(lk) + log(mean(exp.(lk .- maximum(lk))))))
end
M = reduce(hcat, [collect(o) for o in out])'
for (k, lab) in enumerate(("smoothed em 1979Q4", "smoothed em 1980Q1", "P(draw em>0) 1979Q4", "P(draw em>0) 1980Q1", "log S (M=50)"))
    @printf("%-22s mean %8.3f  p05 %8.3f  p50 %8.3f  p95 %8.3f\n", lab, mean(M[:, k]), quantile(M[:, k], 0.05), median(M[:, k]), quantile(M[:, k], 0.95))
end
@printf("share of draws with both smoothed > 0: %.3f;  log W = 2 log(1/2) = %.3f\n", mean((M[:, 1] .> 0) .& (M[:, 2] .> 0)), 2log(0.5))
