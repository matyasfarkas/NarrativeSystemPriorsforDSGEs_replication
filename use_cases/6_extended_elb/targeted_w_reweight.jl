# targeted_w_reweight.jl (2026-11-22)
# Would the targeted (exact reduced) estimator of W change the S/D or AI-G posterior? At every kept draw of the four
# production chains (output_sd_pt, output_ai_gfc: W_hat by 1,000 fixed full paths, column logW) recompute log W by the
# reduction (src/w_reduced.jl, logW_pairs_stream) with N = 1,000 and N = 4,000 fixed draws per block (seeds 1 and 2, as
# SD_WMODE / AI_WMODE = reduced). The posterior with the reduced W is pi0 L S / W_red = (production posterior) x
# W_prod / W_red, so the production draws reweighted by w = exp(logW_prod - logW_red) represent it. Reports the spread of
# d = logW_prod - logW_red across draws, the effective sample size of w, and the shift of each posterior mean (36
# parameters and the share) in units of its posterior standard deviation.
# ENV: TW_NAR (sd | aig). Output: targeted_w_reweight_<nar>.csv (per draw) and targeted_w_reweight_<nar>_summary.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles
const E = ELBNSPHMC
for f in ("sd_narrative.jl", "ai_narrative.jl", "w_reduced.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, ".."))
const NAR = get(ENV, "TW_NAR", "sd")
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
const D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
const OWN = NAR == "sd" ? "output_sd_pt" : "output_ai_gfc"
const WIN = NAR == "sd" ? (221:232) : (168:174)
const CEN, TAU = NAR == "sd" ? (0.5, 0.02) : (0.625, 0.15)
const OBSV = NAR == "sd" ? :pinfobs : :dy
logk(x) = E._normal_logpdf_sd(x, CEN, TAU); const LKMAX = logk(CEN)
groups(sh) = NAR == "sd" ? ([findfirst(==(s), sh) for s in E.SD_SUPPLY], [findfirst(==(s), sh) for s in E.SD_DEMAND]) :
             (n = [findfirst(==(s), sh) for s in (:eb, :eqs)]; (n, setdiff(1:length(sh), n)))
nb = length(WIN)
const A1 = randn(MersenneTwister(1), nb, 4000); const A2 = randn(MersenneTwister(2), nb, 4000)   # = the chains' UR1, UR2 with SD_WN / AI_WN = 4,000
const B1 = randn(MersenneTwister(1), nb, 1000); const B2 = randn(MersenneTwister(2), nb, 1000)   # = UR1, UR2 with WN = 1,000
hdr = nothing; X = Matrix{Float64}(undef, 0, 40); chain = Int[]
for s in 1:4
    global hdr, X, chain
    P = readdlm(joinpath(E.PACKAGE_ROOT, OWN, "draws_seed$s.csv"), ','; header = true)
    hdr = String.(vec(P[2])); X = vcat(X, Float64.(P[1])); append!(chain, fill(s, size(P[1], 1)))
end
n = size(X, 1); r1 = fill(NaN, n); r4 = fill(NaN, n); t0 = time()
# check once that the streaming pair average equals logW_pairs
let th = X[1, 1:36]
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    g1, g2 = groups(sh); c1, c2 = E.reduced_blocks(Float64.(A), Float64.(B), findfirst(==(OBSV), sv), g1, g2, WIN, 240, false)
    a = E.logW_pairs(c1, c2, B1, B2, logk); b = E.logW_pairs_stream(c1, c2, B1, B2, logk, LKMAX)
    @printf("[rw] %s: logW_pairs %.12f, logW_pairs_stream %.12f, diff %.1e\n", NAR, a, b, a - b)
end
for i in 1:n
    try
        par = E._select_combine(cfg)(X[i, 1:36]); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
        g1, g2 = groups(sh); c1, c2 = E.reduced_blocks(Float64.(A), Float64.(B), findfirst(==(OBSV), sv), g1, g2, WIN, 240, false)
        r1[i] = E.logW_pairs_stream(c1, c2, B1, B2, logk, LKMAX); r4[i] = E.logW_pairs_stream(c1, c2, A1, A2, logk, LKMAX)
    catch err
        @printf("[rw] draw %d failed: %s\n", i, sprint(showerror, err)[1:min(end, 80)])
    end
    i % 1000 == 0 && (@printf("[rw] %s %d of %d, %.0fs\n", NAR, i, n, time() - t0); flush(stdout))
end
lwp = X[:, 39]
open(joinpath(@__DIR__, "targeted_w_reweight_$(NAR).csv"), "w") do io
    println(io, "chain,logW_prod,logW_red1000,logW_red4000,share")
    for i in 1:n; @printf(io, "%d,%.5f,%.5f,%.5f,%.5f\n", chain[i], lwp[i], r1[i], r4[i], X[i, 40]); end
end
wq(v, w, p) = (o = sortperm(v); c = cumsum(w[o]); v[o[findfirst(>=(p), c)]])
summ = ["narrative,estimator,mean_d,sd_d,sd_d_within_chain,ess_frac,max_abs_shift_sd,param_max_shift,share_mean,share_mean_rw,share_p05_rw,share_p95_rw,share_p05,share_p95"]
for (lab, r) in (("red1000", r1), ("red4000", r4))
    ok = isfinite.(r); d = lwp[ok] .- r[ok]; Y = X[ok, :]; ch = chain[ok]
    w = exp.(d .- maximum(d)); w ./= sum(w); ess = 1 / sum(abs2, w) / length(w)
    sdw = sqrt(mean([var(d[ch .== c]) for c in 1:4]))
    cols = vcat(1:36, 40); shifts = [(sum(w .* Y[:, j]) - mean(Y[:, j])) / std(Y[:, j]) for j in cols]
    jm = argmax(abs.(shifts)); sh = Y[:, 40]
    push!(summ, @sprintf("%s,%s,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f", NAR, lab, mean(d), std(d), sdw, ess,
          abs(shifts[jm]), hdr[cols[jm]], mean(sh), sum(w .* sh), wq(sh, w, 0.05), wq(sh, w, 0.95), quantile(sh, 0.05), quantile(sh, 0.95)))
    @printf("[rw] %s %s: d = logW_prod - logW_red mean %.4f sd %.4f (within chain %.4f) | ESS/N %.3f | max |mean shift| %.3f sd (%s) | share mean %.4f -> %.4f, 90%% [%.4f, %.4f] -> [%.4f, %.4f] | failed %d\n",
            NAR, lab, mean(d), std(d), sdw, ess, abs(shifts[jm]), hdr[cols[jm]], mean(sh), sum(w .* sh), quantile(sh, 0.05), quantile(sh, 0.95),
            wq(sh, w, 0.05), wq(sh, w, 0.95), sum(.!ok))
end
open(joinpath(@__DIR__, "targeted_w_reweight_$(NAR)_summary.csv"), "w") do io; foreach(r -> println(io, r), summ); end
println("==TW REWEIGHT DONE==")
