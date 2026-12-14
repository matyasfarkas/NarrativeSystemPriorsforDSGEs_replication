# targeted_w_elb.jl (2026-11-22)
# Exact (targeted) normalizing weight of the sign kernels scored at the smoothed policy shocks (plug-in): ELB (Table 2
# columns ELB and E+I: sum of log Phi(em_hat_t / 0.05), 2009Q1-2015Q4, t = 173:200) and, for completeness, AI-V
# (t = 56:57; the paper's AI-V kernel is scored at the shock path itself, where W = 1/4 exactly).
# The smoothed shocks are linear in the data and the data are linear in (x_1, eps_2..eps_T) (same law as history_check.jl:
# x_1 ~ N(0, P0), x_t = A x_{t-1} + B eps_t, observed missing pattern), so em_hat on the window is N(0, Chat) with
# Chat = M M', M = smoothed window shocks of the unit-input data sets (one smoother pass per input). Since
# Phi(x / s) = P(x + s u > 0), W = P(N(0, Chat + s^2 I) > 0), an orthant probability computed by GHK (sign_W_ghk of
# history_check.jl). The tables divide by 2^-28 (compute_mdd.jl) and 2^-2. Reports log W per draw, the change it would
# make to each posterior (importance weights 2^-n / W) and to the log MDD (log mean of the same weights).
# ENV: TE_N (draws per posterior, default 200; the shipped run used 100; Updated always 40), TE_R (100000 GHK draws).
# Output: targeted_w_elb.csv (targeted_w_elb_summary.jl then writes targeted_w_elb_summary.csv).
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
const NS = parse(Int, get(ENV, "TE_N", "200")); const R = parse(Int, get(ENV, "TE_R", "100000"))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
const D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S6 = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final")
function draws(file)
    Xr = readdlm(file, ','); h = String.(Xr[1, :]); Float64.(Xr[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
end
sets = [("elb", draws(joinpath(S6, "draws_elb66_full.csv"))), ("ei", draws(joinpath(S6, "draws_ei66_full.csv"))),
        ("upd", draws(joinpath(S6, "p6_2026-10-30", "stageC", "draws_upd66_10k.csv")))]
logPhi(x) = logcdf(Normal(), x); lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m)))); lmean(v) = lse(v) - log(length(v))
function sign_W_ghk(Sig, rng; s = 0.05, R = R)
    d = size(Sig, 1); L = cholesky(Symmetric(Sig + s^2 * I)).L; lps = zeros(R); u = zeros(d)
    for r in 1:R
        lp = 0.0
        for i in 1:d
            a = (-(i > 1 ? dot(view(L, i, 1:i-1), view(u, 1:i-1)) : 0.0)) / L[i, i]
            lq = logPhi(-a); lp += lq
            u[i] = -invlogcdf(Normal(), log(rand(rng)) + lq)
        end
        lps[r] = lp
    end
    w = exp.(lps .- maximum(lps)); lw = lmean(lps)
    return lw, std(w) / sqrt(R) / mean(w), sum(w)^2 / sum(abs2, w)
end
"Exact covariance of the smoothed policy shocks at the quarters qs under the prior, and the plug-in log S on the data."
function chat(th, qsets)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
    A, B, C, dd, P0 = Float64.(A), Float64.(B), Float64.(C), Float64.(dd), Float64.(P0)
    T = size(dd, 2); n = size(A, 1); q = size(B, 2); em = findfirst(==(:em), sh)
    masks = [BitVector(.!isnan.(view(dd, :, t))) for t in 1:T]; gs = E._gain_store(A, B, C, P0, masks)
    ehat = E._smoothed_shocks(gs, A, B, C, dd)
    F0 = (ev = eigen(Symmetric(P0)); ev.vectors * Diagonal(sqrt.(max.(ev.values, 0))))
    allq = reduce(vcat, collect.(qsets)); Mc = zeros(length(allq), n + q * (T - 1)); c = 0
    simy(x1, s0, j) = begin                                    # data from initial state x1 (s0 = 0) or unit shock j at date s0
        x = copy(x1); y = fill(NaN, size(dd))
        for t in 1:T
            if t > 1; x = A * x; t == s0 && (x .+= view(B, :, j)); end
            s0 > 0 && t < s0 && continue
            yt = C * x; for i in eachindex(yt); masks[t][i] && (y[i, t] = yt[i]); end
        end
        for t in 1:T, i in 1:size(y, 1); masks[t][i] && isnan(y[i, t]) && (y[i, t] = 0.0); end
        y
    end
    for k in 1:n; c += 1; Mc[:, c] = E._smoothed_shocks(gs, A, B, C, simy(F0[:, k], 0, 0))[em, allq]; end
    for s0 in 2:T, j in 1:q; c += 1; Mc[:, c] = E._smoothed_shocks(gs, A, B, C, simy(zeros(n), s0, j))[em, allq]; end
    # linearity check: a random (x_1, eps) path, simulated data and smoother, against the unit-input map
    z = randn(MersenneTwister(5), n); ep = randn(MersenneTwister(6), q, T); x = F0 * z; y = fill(NaN, size(dd))
    for t in 1:T; t > 1 && (x = A * x + B * view(ep, :, t)); yt = C * x; for i in eachindex(yt); masks[t][i] && (y[i, t] = yt[i]); end; end
    lin = maximum(abs.(E._smoothed_shocks(gs, A, B, C, y)[em, allq] .- Mc * vcat(z, vec(ep[:, 2:T]))))
    return Mc * Mc', ehat[em, :], lin
end
rng = MersenneTwister(20261122)
v = sign_W_ghk(Matrix((1.0 - 0.05^2) * I, 28, 28), rng)
@printf("[te] GHK check: N(0, I_28) orthant gives %.5f (exact %.5f), se %.4f\n", v[1], 28 * log(0.5), v[2]); flush(stdout)
rows = ["set,index,logW_elb,se_elb,ess_elb,logS_elb,logW_aiv,se_aiv,logS_aiv,diag_mean,diag_min,eig_min,lin_check,sec"]
qe = 173:200; qv = 56:57; t0 = time()
for (lab, X) in sets
    idx = round.(Int, range(1, size(X, 1); length = lab == "upd" ? 40 : NS))
    for (k, i) in enumerate(idx)
        t1 = time()
        try
            Ch, emh, lin = chat(X[i, :], (qe, qv)); Ce = Ch[1:28, 1:28]; Cv = Ch[29:30, 29:30]
            lw, se, ess = sign_W_ghk(Symmetric(Ce), rng); lwv, sev, _ = sign_W_ghk(Symmetric(Cv), rng)
            lse_ = sum(logPhi(emh[t] / 0.05) for t in qe); lsv = sum(logPhi(emh[t] / 0.05) for t in qv)
            push!(rows, @sprintf("%s,%d,%.5f,%.5f,%.1f,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.2e,%.1f", lab, i, lw, se, ess, lse_, lwv, sev, lsv,
                  mean(diag(Ce)), minimum(diag(Ce)), minimum(eigvals(Symmetric(Ce))), lin, time() - t1))
            @printf("[te] %s %d (%d/%d): log W ELB %.4f (se %.4f, ESS %.0f; 2^-28 gives -19.4081) logS %.3f | AI-V plugin log W %.4f (2^-2 gives -1.3863) | diag Chat mean %.3f min %.3f, min eig %.4f | linearity %.1e | %.1fs\n",
                    lab, i, k, length(idx), lw, se, ess, lse_, lwv, mean(diag(Ce)), minimum(diag(Ce)), minimum(eigvals(Symmetric(Ce))), lin, time() - t1)
        catch err
            @printf("[te] %s %d failed: %s\n", lab, i, sprint(showerror, err)[1:min(end, 120)])
        end
        flush(stdout)
        k % 20 == 0 && open(joinpath(@__DIR__, "targeted_w_elb.csv"), "w") do io; foreach(r -> println(io, r), rows); end
    end
end
open(joinpath(@__DIR__, "targeted_w_elb.csv"), "w") do io; foreach(r -> println(io, r), rows); end
println("==TE ELB DONE==")
