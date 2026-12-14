# 2026-11-18: table entries of the AI Great Recession column (output_ai_gfc, run_ai_rwmh_pt.jl), with the rows and
# estimators of the other Julia columns:
#   convergence: split R-hat per parameter and for the targeted share (four chains);
#   means: posterior means, kappa (Kimball), post-pandemic supply share at the posterior mean (as table_means_v3.jl);
#   targeted share: posterior median and 90 percent interval of the Great Recession share (column "share" of the draws),
#     and the same statistic for the Updated draws (200 draws);
#   log MDD: Geweke MHM as compute_mdd.jl, kernel log pi0 + log L + log S_M - log W_hat (M = MDD_M smoother draws,
#     W_hat over the 1,000 fixed paths of run_ai_rwmh_pt.jl), on the Julia prior; and the export for the Dynare prior
#     correction (mdd_prior_switch_ai.m), as mdd_prior_switch_export.jl.
# ENV: MDD_N (2000), MDD_M (500). Output: ai_postprocess.csv, mdd_s66_ai.csv, mdd_prior_switch_ai.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ai_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
const D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
const B = E.PACKAGE_ROOT; const OUT = joinpath(B, get(ENV, "AI_DIR", "output_ai_gfc"))
const NDR = parse(Int, get(ENV, "MDD_N", "2000")); const MSD = parse(Int, get(ENV, "MDD_M", "500"))
const WIN = E.ai_qindex("2007Q4"):E.ai_qindex("2009Q2"); const CENTER = 0.625; const TAU = 0.15
rng = MersenneTwister(20261119)
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
logK(sh) = -log(TAU) - 0.5 * log(2pi) - 0.5 * ((sh - CENTER) / TAU)^2

ch = [readdlm(joinpath(OUT, "draws_seed$s.csv"), ',', skipstart = 1) for s in 1:4]
X = vcat([Float64.(c[:, 1:36]) for c in ch]...); shr = vcat([Float64.(c[:, 40]) for c in ch]...)
"Split R-hat over the four chains (each split in halves)."
function rhat(cols)
    seg = vcat([[c[1:div(end, 2)], c[div(end, 2)+1:2*div(end, 2)]] for c in cols]...)
    n = length(seg[1]); m = length(seg); mu = mean.(seg); W = mean(var.(seg)); Bv = n * var(mu)
    return sqrt(((n - 1) / n * W + Bv / n) / W)
end
rh = [rhat([Float64.(c[:, k]) for c in ch]) for k in 1:36]; rs = rhat([Float64.(c[:, 40]) for c in ch])
@printf("[ai-post] %d draws; max split R-hat %.4f (%s); share R-hat %.4f\n", size(X, 1), maximum(rh), jn[argmax(rh)], rs)

function solve(th)
    par = E._select_combine(cfg)(th); A, Bm, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    P0 = E._initial_covariance(model, par, A, Bm, cfg, opts, si_)
    return A, Bm, C, dd, P0, sv, sh
end
gidx(sv, sh) = (findfirst(==(:dy), sv), [findfirst(==(s), sh) for s in (:eb, :eqs)], setdiff(1:length(sh), [findfirst(==(s), sh) for s in (:eb, :eqs)]))
th = vec(mean(X; dims = 1)); ix(n) = findfirst(==(n), jn)
tp = th[ix("cprobp")]; fp = th[ix("cfc")]; kap = (1 - 0.99 * tp) * (1 - tp) / tp / ((fp - 1) * 10 + 1)
r = E.logposterior_sd(th, D, model, cfg; mode = :none)
# Updated: Great Recession share at the smoothed shocks of 200 draws
R = readdlm(joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"), ','); h = String.(R[1, :])
Ud = Float64.(R[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
us = Float64[]
for i in round.(Int, range(1, size(Ud, 1); length = 200))
    A, Bm, C, dd, P0, sv, sh = solve(Ud[i, :]); res = E._kalman_filter_smoother_missing(A, Bm, C, P0, dd, cfg.presample_periods)
    push!(us, E.ai_share(A, Bm, res[3], gidx(sv, sh)..., WIN, false))
end
q(v) = (median(v), quantile(v, 0.05), quantile(v, 0.95))
open(joinpath(@__DIR__, "ai_postprocess.csv"), "w") do io
    println(io, "row,value")
    for (n, v) in (("thp", tp), ("thw", th[ix("cprobw")]), ("kappa", kap), ("phi", fp), ("rpi", th[ix("crpi")]), ("rho", th[ix("crr")]),
                   ("sigc", th[ix("csigma")]), ("h", th[ix("chabb")]), ("ll25_at_mean", r[2].ll), ("supply_share_at_mean", 100 * r[2].share),
                   ("gfc_share_med", q(shr)[1]), ("gfc_share_p05", q(shr)[2]), ("gfc_share_p95", q(shr)[3]),
                   ("upd_gfc_share_med", q(us)[1]), ("upd_gfc_share_p05", q(us)[2]), ("upd_gfc_share_p95", q(us)[3]),
                   ("max_rhat", maximum(rh)), ("share_rhat", rs), ("ndraws", size(X, 1)))
        println(io, "$n,$v"); @printf("  %-22s %.5f\n", n, v)
    end
end
flush(stdout)

# log MDD (Julia prior)
QSH = length(solve(X[1, :])[7]); EFIX = randn(MersenneTwister(20261117), QSH, 240, 1000)
idx = round.(Int, range(1, size(X, 1); length = min(NDR, size(X, 1)))); Xs = X[idx, :]; lk = fill(-Inf, length(idx)); t0 = time()
for (k, i) in enumerate(idx)
    try
        t = X[i, :]; tot = E.logposterior_sd(t, D, model, cfg; mode = :none)[1]
        A, Bm, C, dd, P0, sv, sh = solve(t); ip, ni, oi = gidx(sv, sh)
        dr, _, _ = E.simulation_smoother_draws(Float64.(A), Float64.(Bm), Float64.(C), Float64.(P0), Float64.(dd), MSD, rng)
        logS = lse([logK(E.ai_share(A, Bm, view(dr, :, :, j), ip, ni, oi, WIN, false)) for j in 1:MSD]) - log(MSD)
        lw = lse([logK(E.ai_share(A, Bm, view(EFIX, :, :, j), ip, ni, oi, WIN, false)) for j in 1:1000]) - log(1000)
        lk[k] = tot + logS - lw
    catch
    end
    k % 250 == 0 && (@printf("[mdd ai] %d/%d %.0fs\n", k, length(idx), time() - t0); flush(stdout))
end
ok = isfinite.(lk)
μ = vec(mean(X; dims = 1)); Σ = Symmetric(cov(X)); Ci = inv(Σ); ld = logdet(Σ); d = 36
open(joinpath(@__DIR__, "mdd_s66_ai.csv"), "w") do io
    println(io, "p,logmdd")
    for p in 0.1:0.1:0.9
        c = quantile(Chisq(d), p); v = Float64[]
        for k in findall(ok)
            z = Xs[k, :] .- μ; qq = dot(z, Ci * z)
            qq <= c && push!(v, -log(p) - 0.5 * d * log(2pi) - 0.5 * ld - 0.5 * qq - lk[k])
        end
        lm = -(lse(v) - log(count(ok))); println(io, "$p,$lm"); @printf("[mdd ai] p=%.1f log MDD (Julia prior) %.3f\n", p, lm)
    end
end
@printf("[mdd ai] %d of %d kernels finite\n", count(ok), length(ok))
# export for the Dynare prior correction (as mdd_prior_switch_export.jl)
pri = default_estimated_prior_distributions(); lpJ(t) = sum(logpdf(pri[k], t[k]) for k in eachindex(t))
open(joinpath(@__DIR__, "mdd_prior_switch_ai.csv"), "w") do io
    println(io, join(vcat(replace.(jn, r"^z_" => ""), ["lpJ"]), ","))
    for k in eachindex(idx); println(io, join(vcat(Xs[k, :], lpJ(Xs[k, :])), ",")); end
end
println("==AI POST DONE==")
