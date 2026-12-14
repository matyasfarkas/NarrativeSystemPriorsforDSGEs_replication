# 2026-11-19: comparison of the estimators of the normalizing weight W(theta; s) = E_{eps ~ N(0, I)}[ K(s | Psi(theta, eps)) ]
# for the supply-demand narrative (sd, run_sd_rwmh_pt.jl) and the AI Great Recession narrative (aig, run_ai_rwmh_pt.jl),
# at fixed parameter values: four Updated draws and four draws of the S/D posterior (output_sd_pt, per-draw W).
# Estimators, each against a reference of NREF fresh standard-normal paths:
#   mc   : direct Monte Carlo over n = 1,000 NEW paths at each evaluation (NBATCH independent evaluations);
#   crn  : direct Monte Carlo over the 1,000 FIXED paths of the chains (seed 20261117), one evaluation;
#   seq  : the sequential self-normalized importance sampler of run_sd_rwmh_pt.jl (proposal N(center, lambda I) around
#          the best path of the previous evaluation, 20 to 100 draws, stop at ESS > 30), cold start from 1,000 iid paths,
#          then NSEQ successive evaluations at the same theta;
#   simsm: simulate data from the model (same missing pattern), draw the shocks from the simulation smoother given the
#          simulated data, evaluate the kernel; by iterated expectations its mean is W (NSIM draws).
# Reported per estimator: mean and sd of log W_hat minus log W_ref, 1st percentile, paths per evaluation, ESS (seq), seconds
# per evaluation. ENV: WC_NREF (50000), WC_NBATCH (20), WC_NSEQ (50), WC_NSIM (2000), WC_NTHETA (8). Output: w_compare.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ai_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
const NREF = parse(Int, get(ENV, "WC_NREF", "50000")); const NBATCH = parse(Int, get(ENV, "WC_NBATCH", "20"))
const NSEQ = parse(Int, get(ENV, "WC_NSEQ", "50")); const NSIM = parse(Int, get(ENV, "WC_NSIM", "2000")); const NW = 1000
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
const D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
Uraw = readdlm(joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"), ',')
hdr = String.(Uraw[1, :]); Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
thetas = Tuple{String, Vector{Float64}}[]
for (k, i) in enumerate(round.(Int, range(1, size(Ud, 1); length = 4))); push!(thetas, ("upd$k", Ud[i, :])); end
for s in 1:4
    P = readdlm(joinpath(E.PACKAGE_ROOT, "output_sd_pt", "draws_seed$s.csv"), ',', skipstart = 1)
    push!(thetas, ("sdpost$s", Float64.(P[div(size(P, 1), 2), 1:36])))
end
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))

"Solution, initial covariance, data in deviations and kernels (sd, aig) at theta."
function setup(th)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
    A, B, C, dd, P0 = Float64.(A), Float64.(B), Float64.(C), Float64.(dd), Float64.(P0)
    ipp = findfirst(==(:pinfobs), sv); si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    ipy = findfirst(==(:dy), sv); ni = [findfirst(==(s), sh) for s in (:eb, :eqs)]; oi = setdiff(1:length(sh), ni)
    ksd(e) = E._normal_logpdf_sd(E.sd_share(A, B, e, ipp, si, di, 221:232), 0.5, 0.02)
    kai(e) = (sh_ = E.ai_share(A, B, e, ipy, ni, oi, 168:174, false); -log(0.15) - 0.5 * log(2pi) - 0.5 * ((sh_ - 0.625) / 0.15)^2)
    return (A = A, B = B, C = C, dd = dd, P0 = P0, q = length(sh), T = size(dd, 2), k = Dict("sd" => ksd, "aig" => kai))
end
mc(K, q, T, n, rng) = lse([K(randn(rng, q, T)) for _ in 1:n]) - log(n)
"Sequential SNIS (as logW_seq in run_sd_rwmh_pt.jl): cold start, then NSEQ evaluations at the same theta."
function seq_run(K, q, T, rng)
    lk0 = zeros(NW); best = nothing; bk = -Inf
    for j in 1:NW
        e = randn(rng, q, T); lk0[j] = K(e); lk0[j] > bk && (bk = lk0[j]; best = e)
    end
    c = best; λ = 0.3; n = q * T; est = Float64[]; nw = Int[]; essv = Float64[]; t0 = time()
    for r in 1:NSEQ
        lw = Float64[]; lk = Float64[]; bst = c; bk = -Inf; ess = 0.0
        for m in 1:100
            e = c .+ sqrt(λ) .* randn(rng, q, T)
            push!(lw, -0.5 * sum(abs2, e) + 0.5 * sum(abs2, e .- c) / λ + 0.5 * n * log(λ))
            k = K(e); push!(lk, k); k > bk && (bk = k; bst = e)
            if m >= 20
                wn = exp.(lw .- maximum(lw)); ess = sum(wn)^2 / sum(abs2, wn); ess > 30 && break
            end
        end
        push!(est, lse(lw .+ lk) - lse(lw)); push!(nw, length(lw)); push!(essv, ess)
        c = bst; λ = ess < 30 ? min(0.8, λ * 1.1) : (ess > 60 ? max(0.1, λ / 1.1) : λ)
    end
    return est, nw, essv, (time() - t0) / NSEQ
end
"Simulate data with the model and the observed missing pattern, then draw the shocks from the simulation smoother."
function simsm_draws(S, n, rng)
    masks = [BitVector(.!isnan.(view(S.dd, :, t))) for t in 1:S.T]
    gs = E._gain_store(S.A, S.B, S.C, S.P0, masks); cP0 = cholesky(Symmetric(S.P0)).L
    sim() = begin
        x = cP0 * randn(rng, size(S.A, 1)); ep = randn(rng, S.q, S.T); y = fill(NaN, size(S.dd))
        for t in 1:S.T
            t > 1 && (x = S.A * x + S.B * ep[:, t]); yt = S.C * x
            for i in eachindex(yt); masks[t][i] && (y[i, t] = yt[i]); end
        end
        ep, y
    end
    out = Vector{Matrix{Float64}}(undef, n)
    for j in 1:n
        _, y1 = sim()                                   # simulated data set y+
        e2, y2 = sim()                                  # Durbin-Koopman draw from p(eps | y+)
        out[j] = e2 .+ E._smoothed_shocks(gs, S.A, S.B, S.C, y1) .- E._smoothed_shocks(gs, S.A, S.B, S.C, y2)
    end
    return out
end
const EFIX = randn(MersenneTwister(20261117), 7, 240, NW)
rows = String[]; push!(rows, "narrative,theta,estimator,n_paths,err_mean,err_sd,err_p01,ess_mean,sec_per_eval,logW_ref")
rng = MersenneTwister(20261119)
for (lab, th) in thetas[1:parse(Int, get(ENV, "WC_NTHETA", "8"))]
    S = setup(th); @assert S.q == 7 && S.T == 240
    sims = nothing; tsim = NaN
    for nar in ("sd", "aig")
        K = S.k[nar]
        t0 = time(); ref = mc(K, S.q, S.T, NREF, rng); tref = (time() - t0) / NREF
        b = [mc(K, S.q, S.T, NW, rng) for _ in 1:NBATCH] .- ref
        push!(rows, @sprintf("%s,%s,mc,%d,%.5f,%.5f,%.5f,,%.4f,%.5f", nar, lab, NW, mean(b), std(b), quantile(b, 0.01), tref * NW, ref))
        t0 = time(); c = lse([K(view(EFIX, :, :, j)) for j in 1:NW]) - log(NW) - ref; tc = time() - t0
        push!(rows, @sprintf("%s,%s,crn,%d,%.5f,,,,%.4f,%.5f", nar, lab, NW, c, tc, ref))
        est, nw, essv, ts = seq_run(K, S.q, S.T, rng); es = est .- ref
        push!(rows, @sprintf("%s,%s,seq,%.1f,%.5f,%.5f,%.5f,%.2f,%.4f,%.5f", nar, lab, mean(nw), mean(es), std(es), quantile(es, 0.01), mean(essv), ts, ref))
        if sims === nothing; t0 = time(); sims = simsm_draws(S, NSIM, rng); tsim = (time() - t0) / NSIM; end
        lk = [K(e) for e in sims]; ssm = lse(lk) - log(NSIM) - ref
        bs = [lse(lk[rand(rng, 1:NSIM, NSIM)]) - log(NSIM) - ref for _ in 1:200]   # bootstrap sd at n = NSIM
        push!(rows, @sprintf("%s,%s,simsm,%d,%.5f,%.5f,,,%.4f,%.5f", nar, lab, NSIM, ssm, std(bs), tsim * NW, ref))
        @printf("[wc] %s %s ref %.4f | mc err %.4f sd %.4f | crn err %.4f | seq err %.3f sd %.3f n %.0f ESS %.1f | simsm err %.4f (se %.4f)\n",
                nar, lab, ref, mean(b), std(b), c, mean(es), std(es), mean(nw), mean(essv), ssm, std(bs)); flush(stdout)
    end
end
open(joinpath(@__DIR__, "w_compare.csv"), "w") do io; foreach(r -> println(io, r), rows); end
println("==W COMPARE DONE==")
