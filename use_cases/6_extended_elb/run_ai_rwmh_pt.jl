# 2026-11-22: AI_WMODE = reduced: W by the exact reduction of src/w_reduced.jl (pair average over AI_WN fixed standard-normal
# draws per block, seeds 1 and 2, logW_pairs_stream), with a check against 1,000 new full paths every AI_CHECK iterations
# (wcheck_seed<SEED>.csv); AI_TAG names the output folder output_ai_gfc<AI_TAG>. Default AI_WMODE = crn as before.
# 2026-11-18: AI-elicited narrative (OpenAI rank-1 mode, 8_ai_prior/elicitation/PROTOCOL_NOTE.md): the risk-premium and
# investment-specific shocks account for a share 0.625 of the sum of absolute contributions to the change in four-quarter
# output growth over 2007Q4-2009Q2 (t = 168:174), kernel N(share; 0.625, 0.15), normalized at each theta by W(theta)
# (posterior pi0 * L * S / W). Same sampler as run_sd_rwmh_pt.jl (SD_WMODE = crn): S by M simulation-smoother draws
# (pseudo-marginal), W by direct Monte Carlo over WN fixed standard-normal shock paths (seed 20261117). Statistic:
# ai_share (src/ai_narrative.jl). Start: an Updated draw chosen by the seed; proposal covariance from the Updated draws.
# ENV: AI_M (50), AI_SEED (1), AI_ADAPT (5000), AI_KEEP (40000), AI_THIN (10), AI_WN (1000), AI_CHECK (100),
# AI_WTEST (1 = accuracy test of W_hat and exit). Output: output_ai_gfc/draws_seed<SEED>.csv (theta, lp, logS, logW, share).
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ai_narrative.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "w_reduced.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
const M = parse(Int, get(ENV, "AI_M", "50")); const SEED = parse(Int, get(ENV, "AI_SEED", "1"))
const NAD = parse(Int, get(ENV, "AI_ADAPT", "5000")); const NKEEP = parse(Int, get(ENV, "AI_KEEP", "40000"))
const THIN = parse(Int, get(ENV, "AI_THIN", "10")); const WN = parse(Int, get(ENV, "AI_WN", "1000"))
const CHECK = parse(Int, get(ENV, "AI_CHECK", "100"))
const WMODE = get(ENV, "AI_WMODE", "crn"); const TAG = get(ENV, "AI_TAG", "")
const WIN = E.ai_qindex("2007Q4"):E.ai_qindex("2009Q2"); const CENTER = 0.625; const TAU = 0.15
const NAMED = (:eb, :eqs); const OBS = :dy
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
Uraw = readdlm(joinpath(S, "draws_upd66_10k.csv"), ','); hdr = String.(Uraw[1, :])
Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
Σ = cov(Ud); L = cholesky(Symmetric(Σ)).L; d = 36
θ = Ud[round(Int, SEED * size(Ud, 1) / 5), :]
rng = MersenneTwister(SEED + 9000)

lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
logK(sh) = -log(TAU) - 0.5 * log(2pi) - 0.5 * ((sh - CENTER) / TAU)^2
function idx(sv, sh)
    ip = findfirst(==(OBS), sv); ni = [findfirst(==(s), sh) for s in NAMED]; oi = setdiff(1:length(sh), ni)
    return ip, ni, oi
end
const QSH = length(E._solution_matrices_missing(model, E._select_combine(cfg)(θ), dobs, cfg)[7])
const EFIX = randn(MersenneTwister(20261117), QSH, size(dobs, 2), WN)
"log W_hat(theta): log of the average kernel over the WN fixed shock paths (common random numbers)."
function logW_crn(A, B, ip, ni, oi)
    lk = [logK(E.ai_share(A, B, view(EFIX, :, :, j), ip, ni, oi, WIN, false)) for j in 1:WN]
    return lse(lk) - log(WN)
end
const UR1 = randn(MersenneTwister(1), length(WIN), WN); const UR2 = randn(MersenneTwister(2), length(WIN), WN)
"Exact reduction (src/w_reduced.jl): pair average of the kernel over the WN x WN pairs of the fixed block draws UR1, UR2."
function logW_red(A, B, ip, ni, oi)
    c1, c2 = E.reduced_blocks(Float64.(A), Float64.(B), ip, ni, oi, WIN, size(dobs, 2), false)
    return E.logW_pairs_stream(c1, c2, UR1, UR2, logK, logK(CENTER))
end
function logW_mc(th, n)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
    ip, ni, oi = idx(sv, sh)
    lk = [logK(E.ai_share(A, B, randn(rng, length(sh), size(dobs, 2)), ip, ni, oi, WIN, false)) for _ in 1:n]
    return lse(lk) - log(n)
end
"log pi0 + log L + log S - log W_hat at theta, with components."
function post(th)
    bad = (-Inf, (logS = NaN, logW = NaN, share = NaN))
    try
        lp = E._select_logprior(cfg)(th); isfinite(lp) || return bad
        par = E._select_combine(cfg)(th); E.is_determinate(model, par) || return bad
        A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
        P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
        res = E._kalman_filter_smoother_missing(A, B, C, P0, dd, cfg.presample_periods); ll = res[9]
        ip, ni, oi = idx(sv, sh)
        share = E.ai_share(A, B, res[3], ip, ni, oi, WIN, false)
        dr, _, _ = E.simulation_smoother_draws(Float64.(A), Float64.(B), Float64.(C), Float64.(P0), Float64.(dd), M, rng)
        logS = lse([logK(E.ai_share(A, B, view(dr, :, :, j), ip, ni, oi, WIN, false)) for j in 1:M]) - log(M)
        lw = WMODE == "reduced" ? logW_red(A, B, ip, ni, oi) : logW_crn(A, B, ip, ni, oi)
        tot = lp + ll + logS - lw
        return isfinite(tot) ? (tot, (logS = logS, logW = lw, share = share)) : bad
    catch
        return bad
    end
end
if get(ENV, "AI_WTEST", "0") == "1"
    for (lab, th) in (("seed draw", θ), ("other draw", Ud[end, :]))
        ref = [logW_mc(th, 1000) for _ in 1:10]; r = lse(ref) - log(10)
        par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
        @printf("[ai-wtest] %s: log W ref (10 x 1000) %.4f, sd of 1000-draw estimates %.4f, crn n=%d %.4f\n", lab, r, std(ref), WN, logW_crn(A, B, idx(sv, sh)...))
    end
    println("==WTEST DONE=="); exit(0)
end
lp, comp = post(θ)
@printf("[ai-gfc] seed=%d M=%d WN=%d center=%.3f tau=%.3f window %d:%d: lp=%.3f logS=%.3f logW=%.3f share=%.4f\n", SEED, M, WN, CENTER, TAU, first(WIN), last(WIN), lp, comp.logS, comp.logW, comp.share)
@assert isfinite(lp); flush(stdout)
outdir = joinpath(E.PACKAGE_ROOT, "output_ai_gfc$(TAG)"); mkpath(outdir)
wc = WMODE == "reduced" ? open(joinpath(outdir, "wcheck_seed$(SEED).csv"), "w") : nothing
wc === nothing || (println(wc, "it,logW_red,logW_mc"); flush(wc))
logc = log(2.38^2 / d) + log(0.5)
kept = Vector{Vector{Float64}}(); nacc = 0; nwin = 0; t0 = time()
for it in 1:(NAD + NKEEP)
    global θ, lp, comp, logc, nacc, nwin
    prop = θ .+ exp(logc / 2) .* (L * randn(rng, d))
    lpp, cp = post(prop)
    acc = isfinite(lpp) && log(rand(rng)) < lpp - lp
    if acc
        θ = prop; lp = lpp; comp = cp
    end
    if it <= NAD
        logc += (it^-0.6) * ((acc ? 1.0 : 0.0) - 0.25)
    else
        nacc += acc
        (it - NAD) % THIN == 0 && push!(kept, vcat(θ, lp, comp.logS, comp.logW, comp.share))
    end
    nwin += acc
    if it % CHECK == 0
        wc === nothing || (@printf(wc, "%d,%.5f,%.5f\n", it, comp.logW, logW_mc(θ, 1000)); flush(wc))
        @printf("[ai-gfc] it %d (%s) acc %.3f scale %.3f lp %.2f share %.4f logS %.3f logW %.3f %.0fs\n",
                it, it <= NAD ? "adapt" : "keep", nwin / CHECK, exp(logc / 2), lp, comp.share, comp.logS, comp.logW, time() - t0)
        nwin = 0; flush(stdout)
    end
    if it > NAD && (it - NAD) % 5000 == 0   # partial save
        open(joinpath(outdir, "draws_seed$(SEED).csv"), "w") do io
            println(io, join(vcat(jn, ["lp", "logS", "logW", "share"]), ","))
            for r in kept; println(io, join(r, ",")); end
        end
    end
end
open(joinpath(outdir, "draws_seed$(SEED).csv"), "w") do io
    println(io, join(vcat(jn, ["lp", "logS", "logW", "share"]), ","))
    for r in kept; println(io, join(r, ",")); end
end
@printf("[ai-gfc] done: kept %d, acceptance %.3f, %.0fs ==AI GFC DONE==\n", length(kept), nacc / NKEEP, time() - t0)
