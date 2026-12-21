# 2026-12-14: identification diagnostic, Stage 2 (plan we-received-the-following-eager-hopcroft). At the starts and modes of
# 1_irf_matching/twomode/run_twomode66.m (SW07 on 1966Q1-2025Q4), evaluate with the Julia evaluator of the narrative chains:
#   log L on 1966-2004, 2005-2019 given 1966-2004, 2020-2025 given 1966-2019, and 1966-2025 (consistent footnote-9 numbers);
#   log R of each narrative: ELB = sum log Phi(em_hat / 0.05) at the smoothed shocks - log 2^-28;
#   E+I = ELB + inflation-response prior (target base_pinf of elb2019_mpirf.mat; its normalizing constant is a number and
#         is left out); S/D = log S (1,000 simulation-smoother draws) - log W (reduced pair estimator, N = 4,000 per block).
# The IRF kernel (parameter-only) is read from twomode66_points.csv (logK). Output: ident_twomode.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
for f in ("sim_smoother.jl", "sd_narrative.jl", "w_reduced.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, "..")); const T2 = joinpath(U, "1_irf_matching", "twomode")
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
full = reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src])
dat(n) = KeyedArray(full[:, 1:n]; Variable = dst, Time = 1:n)
model = load_sw07_model(); cfg0 = ELBConfig(presample_periods = 4)
const ELBIDX = collect(173:200)
cfgE = ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05)
tgt = vec(matread(joinpath(@__DIR__, "elb2019_mpirf.mat"))["base_pinf"])[1:12]
cfgI = ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05, irf_prior = true, irf_obs = :pinfobs,
                 irf_shock = :em, irf_target = collect(tgt), irf_sd = 0.08, irf_robs_target = 0.25)
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
pts = readdlm(joinpath(T2, "twomode66_points.csv"), ',', skipstart = 1)
labs = String.(pts[:, 1]); logK = Dict(labs[i] => Float64(pts[i, 4]) for i in eachindex(labs))
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
rng = MersenneTwister(20261214)
U1 = randn(MersenneTwister(1), 12, 4000); U2 = randn(MersenneTwister(2), 12, 4000)
ksd(x) = E._normal_logpdf_sd(x, 0.5, 0.02)

"theta in the order of jn from a Dynare mode file (or the start file of a posterior mean)."
function theta_of(f)
    m = matread(joinpath(T2, f)); nm = vec(String.(m["parameter_names"])); x = vec(m["xparam1"])
    return [x[findfirst(==(replace(n, r"^z_" => "")), nm)] for n in jn]
end
files = Dict("upd66_mode" => "upd66_mode.mat", "publ_mode_orig" => "base_from_FT_orig_point_mode.mat",
             "second_mode_orig" => "base_from_FT_alt_point_mode.mat", "irf66_mean" => "irf66_mean_start.mat", "ei66_mean" => "ei66_mean_start.mat")
rows = ["point,ll_6604,ll_0519_given,ll_2025_given,ll_6625,logR_ELB,logR_EI,logS_SD,logW_SD,logR_SD,logK_IRF,cprobp,kappa"]
for lab in labs
    f = startswith(lab, "start_") ? files[replace(lab, "start_" => "")] : "m66_from_" * replace(lab, "mode_from_" => "") * ".mat"
    th = theta_of(f)
    ll(n) = E.logposterior_sd(th, dat(n), model, cfg0; mode = :none)[2].ll
    a, b, c = ll(156), ll(216), ll(240)
    par = E._select_combine(cfgE)(th)
    rE = E.differentiable_kalman_smoother_missing(model, dat(240), par; config = cfgE); nspE = E.elb_nsp_logprior(rE, cfgE)
    rI = E.differentiable_kalman_smoother_missing(model, dat(240), E._select_combine(cfgI)(th); config = cfgI)
    nspI = E.elb_nsp_logprior(rI, cfgI) + E.mp_irf_logprior(rI, cfgI)
    tot, cS = E.logposterior_sd(th, dat(240), model, cfg0; mode = :pm, tau = 0.02, M = 1000, rng = rng)
    A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, E._select_combine(cfg0)(th), dat(240), cfg0)
    ip = findfirst(==(:pinfobs), sv); si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    c1, c2 = E.reduced_blocks(Float64.(A), Float64.(B), ip, si, di, 221:232, 240, false)
    lW = E.logW_pairs_stream(c1, c2, U1, U2, ksd, ksd(0.5))
    tp = th[findfirst(==("cprobp"), jn)]; fp = th[findfirst(==("cfc"), jn)]; kap = (1 - 0.99tp) * (1 - tp) / tp / ((fp - 1) * 10 + 1)
    push!(rows, @sprintf("%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f", lab, a, b - a, c - b, c, nspE - 28log(0.5),
          nspI - 28log(0.5), cS.logS, lW, cS.logS - lW, logK[lab], tp, kap))
    @printf("[ident] %-24s ll66-25 %9.3f (66-04 %8.3f, 05-19|.. %7.3f, 20-25|.. %7.3f) | logR ELB %8.3f E+I %8.3f S/D %7.3f IRF %8.3f | thp %.3f kap %.4f\n",
            lab, c, a, b - a, c - b, nspE - 28log(0.5), nspI - 28log(0.5), cS.logS - lW, logK[lab], tp, kap); flush(stdout)
end
open(joinpath(@__DIR__, "ident_twomode.csv"), "w") do io; foreach(r -> println(io, r), rows); end
println("==IDENT TWOMODE DONE==")
