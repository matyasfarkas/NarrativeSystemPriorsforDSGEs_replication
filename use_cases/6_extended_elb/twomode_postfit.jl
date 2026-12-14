# 2026-11-11: do the post-2004 data choose between the two modes that fit 1966-2004 equally well?
# Published mode and the second (Farkas-Tatar) mode, both estimated on the ORIGINAL SW07 data (1_irf_matching/twomode),
# evaluated with one evaluator (table_posterior_means.jl convention) on the current-vintage 1966-2025 data (2020Q1-Q3
# missing): log L 1966-2004, 2005-2019 given 1966-2004, 2020-2025 given 1966-2019, and 1966-2025.
using ELBNSPHMC, MAT, AxisKeys, Statistics, Printf, DelimitedFiles
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
full = reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src])
dat(n) = KeyedArray(full[:, 1:n]; Variable = dst, Time = 1:n)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
T = joinpath(U, "1_irf_matching", "twomode")
for (lab, f) in (("published mode", "publ_mode.mat"), ("second mode", "base_from_FT_alt_point_mode.mat"))
    m = matread(joinpath(T, f)); nm = vec(String.(m["parameter_names"])); x = vec(m["xparam1"])
    th = [x[findfirst(==(replace(n, r"^z_" => "")), nm)] for n in jn]
    ll(n) = E.logposterior_sd(th, dat(n), model, cfg; mode = :none)[2].ll
    a, b, c = ll(156), ll(216), ll(240)
    tp = th[findfirst(==("cprobp"), jn)]; fp = th[findfirst(==("cfc"), jn)]
    @printf("%-15s theta_p %.3f kappa %.4f | logL 66-04 %.2f | 05-19|66-04 %.2f | 20-25|66-19 %.2f | 66-25 %.2f\n", lab, tp,
            (1 - 0.99tp) * (1 - tp) / tp / ((fp - 1) * 10 + 1), a, b - a, c - b, c)
end
println("==TWOMODE POSTFIT DONE==")
