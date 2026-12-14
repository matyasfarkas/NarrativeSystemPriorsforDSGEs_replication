# 2026-11-17: log marginal data density on 1966Q1-2025Q4 (2020Q1-Q3 missing, presample 4) for the columns the Julia
# evaluator covers, each from its own posterior draws (no Bayes factor against Updated): Geweke (1999) modified harmonic
# mean with a truncated normal at the posterior mean and covariance, truncation p = 0.1..0.9, reported at p = 0.5.
# Kernel = normalized prior x likelihood:
#   upd : log pi0 + log L                                         (draws_upd66_10k.csv, Dynare draws, z_ prefix dropped)
#   elb : log pi0 + log L + sum log Phi(em_t/0.05) + 28 log 2      (sign prior divided by W = 2^-28 at each theta)
#   ei  : elb kernel + inflation-response kernel - log Z_irf       (Z_irf = E_pi0[K_irf] over prior draws that solve)
#   sd  : log pi0 + log L + log S_M - log W_hat                    (S by MDD_M smoother draws; W_hat over the 1,000 fixed
#                                                                    paths of run_sd_rwmh_pt.jl, seed 20261117)
# pi0 is the SW07 prior restricted to determinacy in every column (the same truncation; its mass is not divided out).
# ENV: MDD_COLS (comma list, default upd,elb,ei,sd), MDD_N (draws per column, 2000), MDD_M (smoother draws for S, 500),
# MDD_NZ (prior draws for Z_irf, 5000), MDD_NOISE (1 = only the noise test of log S_M at three draws, then exit).
# Output: mdd_s66_<col>.csv (p, logmdd) and a summary line per column.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
full = reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src])
const D = KeyedArray(full; Variable = dst, Time = 1:240)
const ELBIDX = collect(173:200)
model = load_sw07_model()
cfg0 = ELBConfig(presample_periods = 4)
cfgE = ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05)
tgt = vec(matread(joinpath(@__DIR__, "elb2019_mpirf.mat"))["base_pinf"])[1:12]
cfgEI = ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05,
                  irf_prior = true, irf_obs = :pinfobs, irf_shock = :em, irf_target = collect(tgt), irf_sd = 0.08, irf_robs_target = 0.25)
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
const B = E.PACKAGE_ROOT
const NDR = parse(Int, get(ENV, "MDD_N", "2000")); const MSD = parse(Int, get(ENV, "MDD_M", "500"))
const NZ = parse(Int, get(ENV, "MDD_NZ", "5000"))
rng = MersenneTwister(20261118)
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))

"ELB-package log posterior (prior, determinacy, likelihood, sign kernel, inflation-response kernel), as run_elb_full_rwmh.jl."
function post_elb(th, cfg)
    try
        lp = E._select_logprior(cfg)(th); isfinite(lp) || return -Inf, 0.0
        par = E._select_combine(cfg)(th); E.is_determinate(model, par) || return -Inf, 0.0
        r = E.differentiable_kalman_smoother_missing(model, D, par; config = cfg)
        irf = E.mp_irf_logprior(r, cfg)
        return lp + r.loglikelihood + E.elb_nsp_logprior(r, cfg) + irf, irf
    catch
        return -Inf, 0.0
    end
end

# W for S/D: identical construction to run_sd_rwmh_pt.jl (SD_WMODE = crn, SD_WN = 1000)
const WIN = 221:232; const TAU = 0.02
function wsetup(th)
    par = E._select_combine(cfg0)(th)
    A, Bm, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg0)
    ip = findfirst(==(:pinfobs), sv)
    si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    return A, Bm, ip, si, di, length(sh)
end
logK(A, Bm, eps, ip, si, di) = E._normal_logpdf_sd(E.sd_share(A, Bm, eps, ip, si, di, WIN), 0.5, TAU)

function load_julia(dir)
    fs = filter(f -> startswith(f, "draws_seed"), readdir(joinpath(B, dir)))
    vcat([Float64.(readdlm(joinpath(B, dir, f), ',', skipstart = 1)[:, 1:36]) for f in fs]...)
end
function load_dynare(f)
    R = readdlm(f, ','); h = String.(R[1, :])
    Float64.(R[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
end

"Geweke modified harmonic mean: log m = -log mean_i[ f(theta_i) / k(theta_i) ], f truncated normal; moments from X."
function mhm(X, Xs, lk; ps = 0.1:0.1:0.9)
    μ = vec(mean(X; dims = 1)); Σ = Symmetric(cov(X)); Ci = inv(Σ); ld = logdet(Σ); d = size(X, 2)
    out = Float64[]
    for p in ps
        c = quantile(Chisq(d), p)
        v = Float64[]
        for i in axes(Xs, 1)
            z = Xs[i, :] .- μ; q = dot(z, Ci * z)
            q <= c && push!(v, -log(p) - 0.5 * d * log(2pi) - 0.5 * ld - 0.5 * q - lk[i])
        end
        push!(out, -(lse(v) - log(size(Xs, 1))))
    end
    return collect(ps), out
end

if get(ENV, "MDD_NOISE", "0") == "1"
    X = load_julia("output_sd_pt")
    for i in (1, 8000, 16000), M in (50, 200, 500)
        th = X[i, :]; v = [E.logposterior_sd(th, D, model, cfg0; mode = :pm, tau = TAU, M = M, rng = rng)[2].logS for _ in 1:10]
        @printf("[noise] draw %5d M=%3d: log S mean %.3f sd %.3f\n", i, M, mean(v), std(v)); flush(stdout)
    end
    exit(0)
end

S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
cols = split(get(ENV, "MDD_COLS", "upd,elb,ei,sd"), ",")
logZ = 0.0
if "ei" in cols
    pri = default_estimated_prior_distributions(); lk = Float64[]; nsol = 0
    for j in 1:NZ
        th = [rand(rng, p) for p in pri]
        try
            par = E._select_combine(cfgEI)(th); E.is_determinate(model, par) || continue
            r = E.differentiable_kalman_smoother_missing(model, D, par; config = cfgEI)
            push!(lk, E.mp_irf_logprior(r, cfgEI)); global nsol += 1
        catch
        end
    end
    global logZ = lse(lk) - log(length(lk))
    w = exp.(lk .- maximum(lk)); @printf("[Z_irf] %d of %d prior draws solve; log Z %.3f; ESS of K %.1f\n", nsol, NZ, logZ, sum(w)^2 / sum(abs2, w)); flush(stdout)
    get(ENV, "MDD_ZONLY", "0") == "1" && (println("==Z ONLY DONE=="); exit(0))
end
for col in cols
    X = col == "upd" ? load_dynare(joinpath(S, "draws_upd66_10k.csv")) :
        col == "elb" ? load_julia("output_elb_full_ext") : col == "ei" ? load_julia("output_ei_full") : load_julia("output_sd_pt")
    idx = round.(Int, range(1, size(X, 1); length = min(NDR, size(X, 1)))); Xs = X[idx, :]
    lk = fill(-Inf, length(idx)); t0 = time()
    if col == "sd"
        EFIX = randn(MersenneTwister(20261117), wsetup(X[1, :])[6], 240, 1000)
    end
    for (k, i) in enumerate(idx)
        th = X[i, :]
        if col == "upd"
            lk[k] = E.logposterior_sd(th, D, model, cfg0; mode = :none)[1]
        elseif col == "elb"
            lk[k] = post_elb(th, cfgE)[1] + 28 * log(2)
        elseif col == "ei"
            lk[k] = post_elb(th, cfgEI)[1] + 28 * log(2) - logZ
        else
            tot = E.logposterior_sd(th, D, model, cfg0; mode = :pm, tau = TAU, M = MSD, rng = rng)[1]
            A, Bm, ip, si, di, q = wsetup(th)
            lw = lse([logK(A, Bm, view(EFIX, :, :, j), ip, si, di) for j in 1:1000]) - log(1000)
            lk[k] = tot - lw
        end
        k % 250 == 0 && (@printf("[mdd %s] %d/%d %.0fs\n", col, k, length(idx), time() - t0); flush(stdout))
    end
    ok = isfinite.(lk); nbad = count(!, ok)
    ps, lm = mhm(X, Xs[ok, :], lk[ok])
    open(joinpath(@__DIR__, "mdd_s66_$(col).csv"), "w") do io
        println(io, "p,logmdd"); for (p, l) in zip(ps, lm); println(io, "$p,$l"); end
    end
    @printf("[MDD %s] log MDD at p=0.5: %.2f | range over p=0.1..0.9: %.2f to %.2f | draws %d (%d non-finite dropped) | %.0fs\n",
            col, lm[5], minimum(lm), maximum(lm), length(idx), nbad, time() - t0); flush(stdout)
end
println("==MDD DONE==")
