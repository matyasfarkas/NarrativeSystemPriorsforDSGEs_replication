# 2026-11-09: supply share of the 2021-2023 surge (at the smoothed shocks) at 2000 evenly spaced Updated 1966-2025 posterior draws
# (draws_upd66_10k.csv), with the Julia evaluator (parity with Dynare: val_sd_exact.jl). Output: shares_updated_draws.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, Printf, DelimitedFiles, Distributions, Random
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
R = readdlm(joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"), ',')
h = String.(R[1, :]); D = Float64.(R[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
idx = round.(Int, range(1, size(D, 1); length = 2000))
sh = [E.logposterior_sd(D[j, :], dobs, model, cfg; mode = :none)[2].share for j in idx]
open(joinpath(@__DIR__, "shares_updated_draws.csv"), "w") do io; println(io, "share"); foreach(s -> println(io, s), sh); end
v = filter(isfinite, sh); @printf("Updated draws: n %d mean %.4f median %.4f [p5 %.4f, p95 %.4f]\n", length(v), mean(v), median(v), quantile(v, .05), quantile(v, .95))
