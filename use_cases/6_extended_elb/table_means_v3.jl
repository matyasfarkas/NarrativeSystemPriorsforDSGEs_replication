# 2026-11-13 v3: adds the r* column (draws_rstar66_10k.csv, 1966-2025; its parameters evaluated in SW07 without the wedge);
# VIX now the importance-weighted mean (draws_vix66_is.csv). Output table_means_v3.csv. Run with TC_ELBDIR=output_elb_full_ext.
# 2026-11-12: the applications table on the COMMON sample, every column a posterior mean on 1966Q1-2025Q4 current-vintage
# data (2020Q1-Q3 missing), except Published (the original SW07 posterior, 1966-2004, the reference). r* dropped.
# Columns: Published, Updated, IRF, HF, VIX (importance-weighted HF draws, vix66_full_weights.m), Shadow, ELB, E+I
# (run_elb_full_rwmh.jl), Volcker (run_volcker_full_rwmh.jl), S/D exact (run_sd_rwmh.jl :pm). Same evaluator and rows as
# table_posterior_means.jl, plus log L 1966-2019 and the Kish effective sample size of the VIX weights.
# Output: table_means_common.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, Printf, DelimitedFiles, Distributions, Random
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
full = reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src])
dat(n) = KeyedArray(full[:, 1:n]; Variable = dst, Time = 1:n)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final")
function mean_dynare(f; weights = false)
    R = readdlm(f, ','); h = String.(R[1, :]); X = Float64.(R[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
    weights || return vec(mean(X; dims = 1)), size(X, 1), NaN
    lw = Float64.(R[2:end, findfirst(==("logw"), h)]); w = exp.(lw .- maximum(lw)); w ./= sum(w)
    return vec(sum(X .* w; dims = 1)), size(X, 1), 1 / sum(w .^ 2)
end
function mean_julia(dir)
    fs = filter(f -> startswith(f, "draws_seed"), readdir(dir))
    D = vcat([readdlm(joinpath(dir, f), ',', skipstart = 1) for f in fs]...)
    return vec(mean(Float64.(D[:, 1:36]); dims = 1)), size(D, 1), NaN
end
"Mode in a two-column name,value file (point_vix66.csv): the VIX column stays a mode when the importance sample is not available."
function point_csv(f)
    R = readdlm(f, ','); nm = String.(R[:, 1]); v = Float64.(R[:, 2])
    return [v[findfirst(==(replace(n, r"^z_" => "")), nm)] for n in jn], 1, NaN
end
B = E.PACKAGE_ROOT
spec = [("Published", () -> mean_dynare(joinpath(S, "p6_2026-10-30", "stageC", "draws_publ_10k.csv"))),
        ("Updated",   () -> mean_dynare(joinpath(S, "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"))),
        ("IRF",       () -> mean_dynare(joinpath(S, "p6_2026-10-30", "stageC", "draws_irf66_10k.csv"))),
        ("HF",        () -> mean_dynare(joinpath(S, "p6_2026-10-30", "stageC", "draws_hf66_10k.csv"))),
        ("VIX",       () -> isfile(joinpath(S, "draws_vix66_is.csv")) ? mean_dynare(joinpath(S, "draws_vix66_is.csv"); weights = true) : point_csv(joinpath(S, "point_vix66.csv"))),
        ("Shadow",    () -> mean_dynare(joinpath(S, "draws_shadow66_10k.csv"))),
        ("rstar",     () -> mean_dynare(joinpath(S, "draws_rstar66_10k.csv"))),
        ("ELB",       () -> mean_julia(joinpath(B, get(ENV, "TC_ELBDIR", "output_elb_full")))),
        ("E+I",       () -> mean_julia(joinpath(B, "output_ei_full"))),
        ("Volcker",   () -> mean_julia(joinpath(B, "output_volcker_full"))),
        ("S/D",       () -> mean_julia(joinpath(B, "output_sd_pt")))]
cols = Pair{String,Vector{Float64}}[]; info = Dict{String,Tuple{Int,Float64}}()
for (lab, f) in spec
    try
        m, n, ess = f(); push!(cols, lab => m); info[lab] = (n, ess)
        @printf("%-9s n=%d ESS=%s\n", lab, n, isnan(ess) ? "-" : @sprintf("%.1f", ess))
    catch err
        @printf("%-9s SKIPPED (%s)\n", lab, sprint(showerror, err)[1:min(end, 120)])
    end
end
ix(n) = findfirst(==(n), jn)
names = ["thp", "thw", "kappa", "phi", "rpi", "rho", "sigc", "h", "ll04", "ll19_given04", "ll19", "ll25", "logprior", "share", "ndraws", "ess"]
open(joinpath(@__DIR__, "table_means_v3.csv"), "w") do io
    println(io, "row," * join(first.(cols), ","))
    rows = Dict{String,Vector{Float64}}()
    for (lab, th) in cols
        tp = th[ix("cprobp")]; fp = th[ix("cfc")]; kap = (1 - 0.99 * tp) * (1 - tp) / tp / ((fp - 1) * 10 + 1)
        l04 = E.logposterior_sd(th, dat(156), model, cfg; mode = :none)[2].ll
        l19 = E.logposterior_sd(th, dat(216), model, cfg; mode = :none)[2].ll
        r25 = E.logposterior_sd(th, dat(240), model, cfg; mode = :none)
        rows[lab] = [tp, th[ix("cprobw")], kap, fp, th[ix("crpi")], th[ix("crr")], th[ix("csigma")], th[ix("chabb")],
                     l04, l19 - l04, l19, r25[2].ll, r25[2].lp, 100 * r25[2].share, info[lab]...]
    end
    for (k, n) in enumerate(names)
        println(io, n * "," * join([@sprintf("%.6f", rows[c][k]) for c in first.(cols)], ","))
        @printf("%-13s %s\n", n, join([@sprintf("%10.4f", rows[c][k]) for c in first.(cols)], " "))
    end
end
println("==TABLE COMMON DONE==")
