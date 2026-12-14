# 2026-11-22: SD_WMODE = reduced: W by the exact reduction of src/w_reduced.jl (pair average over SD_WN fixed standard-normal
# draws per block, seeds 1 and 2, logW_pairs_stream), for the verification of the targeted estimator; run with SD_TAG.
# 2026-11-19: SD_WMODE = mc adds W by direct Monte Carlo over SD_WN NEW standard-normal paths at every evaluation (no
# common random numbers), for the comparison of the three W estimators (crn, mc, seq); run with SD_TAG=_mc.
# 2026-11-17 (b): the sequential sampler below collapsed in this dimension (7 x 240 shock path: ESS = 1, log W_seq -35 to
# -111 against ~0.4 by direct MC; the chain locked on the most extreme overestimate of 1/W, acceptance 0; output moved to
# output_sd_pt_INVALID_seqcollapse_2026-11-16; old script kept as run_sd_rwmh_pt_seqSNIS_collapsed.jl). Default now
# SD_WMODE = crn: W by direct Monte Carlo over SD_WN fixed standard-normal shock paths drawn once (common random numbers),
# so W_hat(theta) is a deterministic smooth function of theta and the chain targets pi0 * L * S / W_hat exactly (S stays
# pseudo-marginal). SD_WMODE = seq keeps the sequential sampler. SD_WTEST = 1 runs the accuracy test of W_hat and exits.
# 2026-11-17: supply-demand narrative with the kernel normalized at EACH parameter draw (posterior pi0 * L * S / W).
# Copy of run_sd_rwmh.jl (SD_MODE = pm: S by M simulation-smoother draws, pseudo-marginal) plus W(theta; s) =
# E_{eps ~ N(0, I)}[ N(share(theta, eps); 0.5, tau) ], the prior plausibility of the narrative at theta, estimated by the
# sequential importance sampler of the paper's appendix (port of 3_narrative_restrictions/post_pandemic/
# sequential_weight_computation.m): proposal N(center, lambda I) around the best shock path of the previous evaluation,
# weights p(eps)/q(eps), adaptive stopping (>= 20 draws, ESS > 30, at most 100), self-normalized estimate; cold start with
# 1,000 iid draws; every SD_CHECK iterations a direct Monte Carlo check with 1,000 iid draws (flag if |W_seq/W_mc - 1| > 0.10);
# lambda adapts within [0.1, 0.8]. The share is computed on the shock path itself (sd_share), so no smoothing is needed.
# ENV as run_sd_rwmh.jl plus SD_START_PM (1 = start at the last draw of output_sd_pm/draws_seed<SEED>.csv), SD_CHECK (100).
# Output: output_sd_pt<tag>/draws_seed<SEED>.csv (theta, lp, logS, logW, share) and wcheck_seed<SEED>.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "w_reduced.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
const M = parse(Int, get(ENV, "SD_M", "50")); const TAU = parse(Float64, get(ENV, "SD_TAU", "0.02"))
const SEED = parse(Int, get(ENV, "SD_SEED", "1")); const NAD = parse(Int, get(ENV, "SD_ADAPT", "5000"))
const NKEEP = parse(Int, get(ENV, "SD_KEEP", "40000")); const THIN = parse(Int, get(ENV, "SD_THIN", "10"))
const TAG = get(ENV, "SD_TAG", ""); const CHECK = parse(Int, get(ENV, "SD_CHECK", "100"))
const WIN = 221:232
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
Uraw = readdlm(joinpath(S, "draws_upd66_10k.csv"), ','); hdr = String.(Uraw[1, :])
Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
Σ = cov(Ud); L = cholesky(Symmetric(Σ)).L; d = 36
P = readdlm(joinpath(E.PACKAGE_ROOT, "output_sd_pm", "draws_seed$(SEED).csv"), ',', skipstart = 1)
θ = Float64.(P[end, 1:36])
rng = MersenneTwister(SEED + 7000)

lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
"Solution matrices and indices for W at theta (no data needed beyond the solution)."
function wsetup(th)
    par = E._select_combine(cfg)(th)
    A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
    ip = findfirst(==(:pinfobs), sv)
    si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    return A, B, ip, si, di, length(sh)
end
logK(A, B, eps, ip, si, di) = E._normal_logpdf_sd(E.sd_share(A, B, eps, ip, si, di, WIN), 0.5, TAU)
"Direct Monte Carlo: log of the average kernel over n iid standard-normal shock paths; also returns the best path."
function logW_mc(th, n)
    A, B, ip, si, di, q = wsetup(th); T = size(dobs, 2)
    lk = zeros(n); best = nothing; bk = -Inf
    for j in 1:n
        e = randn(rng, q, T); lk[j] = logK(A, B, e, ip, si, di)
        lk[j] > bk && (bk = lk[j]; best = e)
    end
    return lse(lk) - log(n), best
end
mutable struct SeqState; center::Union{Nothing, Matrix{Float64}}; lambda::Float64; end
const SEQ = SeqState(nothing, 0.3)
"Sequential SNIS estimate of log W at theta (updates the proposal center and lambda)."
function logW_seq(th)
    if SEQ.center === nothing
        lw0, best0 = logW_mc(th, 1000); SEQ.center = best0
        return lw0, 1000, 1000.0
    end
    A, B, ip, si, di, q = wsetup(th); c = SEQ.center; λ = SEQ.lambda; n = length(c)
    lw = Float64[]; lk = Float64[]; best = c; bk = -Inf; ess = 0.0
    for m in 1:100
        e = c .+ sqrt(λ) .* randn(rng, size(c))
        push!(lw, -0.5 * sum(abs2, e) + 0.5 * sum(abs2, e .- c) / λ + 0.5 * n * log(λ))
        k = logK(A, B, e, ip, si, di); push!(lk, k)
        k > bk && (bk = k; best = e)
        if m >= 20
            wn = exp.(lw .- maximum(lw)); ess = sum(wn)^2 / sum(abs2, wn)
            ess > 30 && break
        end
    end
    est = lse(lw .+ lk) - lse(lw)
    SEQ.center = best
    SEQ.lambda = ess < 30 ? min(0.8, λ * 1.1) : (ess > 60 ? max(0.1, λ / 1.1) : λ)
    return est, length(lw), ess
end
const WMODE = get(ENV, "SD_WMODE", "crn"); const WN = parse(Int, get(ENV, "SD_WN", "200"))
const QSH = wsetup(θ)[6]
const EFIX = randn(MersenneTwister(20261117), QSH, size(dobs, 2), WN)
"Direct Monte Carlo with common random numbers: log of the average kernel over the WN fixed shock paths EFIX."
function logW_crn(th)
    A, B, ip, si, di, q = wsetup(th)
    lk = [logK(A, B, view(EFIX, :, :, j), ip, si, di) for j in 1:WN]
    return lse(lk) - log(WN), WN, Float64(WN)
end
const UR1 = randn(MersenneTwister(1), length(WIN), WN); const UR2 = randn(MersenneTwister(2), length(WIN), WN)
"Exact reduction (src/w_reduced.jl): pair average of the kernel over the WN x WN pairs of the fixed block draws UR1, UR2."
function logW_red(th)
    A, B, ip, si, di, q = wsetup(th)
    c1, c2 = E.reduced_blocks(Float64.(A), Float64.(B), ip, si, di, WIN, size(dobs, 2), false)
    lk(x) = E._normal_logpdf_sd(x, 0.5, TAU)
    return E.logW_pairs_stream(c1, c2, UR1, UR2, lk, lk(0.5)), WN, Float64(WN)
end
if get(ENV, "SD_WTEST", "0") == "1"
    th2 = Float64.(readdlm(joinpath(E.PACKAGE_ROOT, "output_sd_pm", "draws_seed$(SEED == 1 ? 2 : 1).csv"), ',', skipstart = 1)[end, 1:36])
    for (lab, th) in (("start", θ), ("other", th2))
        ref = [logW_mc(th, 1000)[1] for _ in 1:10]; r = lse(ref) - log(10)
        @printf("[wtest] %s: log W ref (10 x 1000) %.4f, sd of the 1000-draw estimates %.4f\n", lab, r, std(ref))
        for n in (100, 200, 500)
            t1 = time(); v = [logW_mc(th, n)[1] for _ in 1:100]; dt = (time() - t1) / 100
            @printf("[wtest] %s n=%d: mean %.4f sd %.4f min %.4f p01 %.4f (vs ref) time/call %.3fs\n", lab, n, mean(v), std(v),
                    minimum(v) - r, quantile(v, 0.01) - r, dt)
        end
        @printf("[wtest] %s crn n=%d: %.4f (vs ref %.4f)\n", lab, WN, logW_crn(th)[1] - r, r); flush(stdout)
    end
    println("==WTEST DONE=="); exit(0)
end
function post(th)
    tot, c = E.logposterior_sd(th, dobs, model, cfg; mode = :pm, tau = TAU, M = M, rng = rng)
    isfinite(tot) || return (-Inf, (logS = NaN, logW = NaN, share = NaN, nW = 0, ess = NaN))
    lw, nW, ess = WMODE == "crn" ? logW_crn(th) : WMODE == "reduced" ? logW_red(th) : WMODE == "mc" ? (logW_mc(th, WN)[1], WN, Float64(WN)) : logW_seq(th)
    return (tot - lw, (logS = c.logS, logW = lw, share = c.share, nW = nW, ess = ess))
end
lp, comp = post(θ)
@printf("[sd-pt] seed=%d M=%d tau=%.3f start=end of output_sd_pm seed %d: lp=%.3f logS=%.3f logW=%.3f share=%.4f\n", SEED, M, TAU, SEED, lp, comp.logS, comp.logW, comp.share)
@assert isfinite(lp); flush(stdout)
outdir = joinpath(E.PACKAGE_ROOT, "output_sd_pt$(TAG)"); mkpath(outdir)
wc = open(joinpath(outdir, "wcheck_seed$(SEED).csv"), "w"); println(wc, "it,logW_seq,logW_mc,rel_diff,nW,ess,lambda"); flush(wc)
logc = log(2.38^2 / d) + log(0.5)
kept = Vector{Vector{Float64}}(); nacc = 0; nwin = 0; t0 = time(); essv = Float64[]; nWv = Int[]
for it in 1:(NAD + NKEEP)
    global θ, lp, comp, logc, nacc, nwin
    prop = θ .+ exp(logc / 2) .* (L * randn(rng, d))
    lpp, cp = post(prop)
    isfinite(lpp) && (push!(essv, cp.ess); push!(nWv, cp.nW))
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
        lmc, _ = logW_mc(θ, 1000); rd = exp(comp.logW - lmc) - 1
        @printf(wc, "%d,%.5f,%.5f,%.4f,%d,%.2f,%.3f\n", it, comp.logW, lmc, rd, comp.nW, comp.ess, SEQ.lambda); flush(wc)
        @printf("[sd-pt] it %d (%s) acc %.3f scale %.3f lp %.2f share %.4f logW seq %.3f mc %.3f (%s) nW %.0f ESS %.1f lambda %.2f %.0fs\n",
                it, it <= NAD ? "adapt" : "keep", nwin / CHECK, exp(logc / 2), lp, comp.share, comp.logW, lmc,
                abs(rd) > 0.10 ? "FLAG" : "ok", mean(nWv), mean(essv), SEQ.lambda, time() - t0)
        nwin = 0; empty!(essv); empty!(nWv); flush(stdout)
    end
end
close(wc)
open(joinpath(outdir, "draws_seed$(SEED).csv"), "w") do io
    println(io, join(vcat(jn, ["lp", "logS", "logW", "share"]), ","))
    for r in kept; println(io, join(r, ",")); end
end
@printf("[sd-pt] done: kept %d, acceptance %.3f, %.0fs ==SD PT DONE==\n", length(kept), nacc / NKEEP, time() - t0)
