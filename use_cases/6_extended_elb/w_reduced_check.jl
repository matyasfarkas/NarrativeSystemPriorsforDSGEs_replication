# 2026-11-20: checks of the reduced estimator of W (src/w_reduced.jl) against the full-dimension results of w_compare.jl.
#   (1) exactness: the share from the linear block maps equals sd_share / ai_share on random shock paths;
#   (2) accuracy and cost at the 8 theta of w_compare.jl: pair average with N = 1,000 per block, fixed draws (crn) and
#       20 replications with new draws (mc), against logW_ref of w_compare.csv (50,000 full paths) and against a reduced
#       reference (pair average with N = 4,000 new draws);
#   (3) the sequential importance sampler moved to the reduced space (24 or 14 standard-normal coordinates): proposal
#       alpha N(0, I) + (1 - alpha) N(mu, Sigma_f), with mu and Sigma_f the kernel-weighted moments of the previous
#       evaluation and a rejuvenation (refit on new prior draws) every 5th evaluation; run along 200 consecutive draws of
#       the S/D chain (output_sd_pt seed 1), m draws per evaluation.
# ENV: WR_M (200), WR_ALPHA (0.3), WR_REJ (5). Output: w_reduced_check.csv, w_reduced_seq.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ai_narrative.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "w_reduced.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
const MSEQ = parse(Int, get(ENV, "WR_M", "200")); const ALPHA = parse(Float64, get(ENV, "WR_ALPHA", "0.3")); const REJ = parse(Int, get(ENV, "WR_REJ", "5"))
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
WC = readdlm(joinpath(@__DIR__, "w_compare.csv"), ',', skipstart = 1)
wref(nar, lab) = Float64(WC[findfirst(i -> WC[i, 1] == nar && WC[i, 2] == lab && WC[i, 3] == "mc", 1:size(WC, 1)), 10])
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
ksd(x) = E._normal_logpdf_sd(x, 0.5, 0.02); kai(x) = E._normal_logpdf_sd(x, 0.625, 0.15)
"Narrative definitions at theta: block Cholesky factors, kernel, and the full-dimension share for the exactness check."
function narr(th)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    A = Float64.(A); B = Float64.(B); T = size(dd, 2)
    ipp = findfirst(==(:pinfobs), sv); si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    ipy = findfirst(==(:dy), sv); ni = [findfirst(==(s), sh) for s in (:eb, :eqs)]; oi = setdiff(1:length(sh), ni)
    Psd = E.ir_row(A, B, ipp, T); Pai = E.ir_row(A, B, ipy, T)
    return Dict(
        "sd" => (c = E.reduced_blocks(A, B, ipp, si, di, 221:232, T, false), k = ksd, nb = 12,
                 L = (E.group_map(Psd, si, 221:232, T, false), E.group_map(Psd, di, 221:232, T, false)), g = (si, di),
                 full = e -> E.sd_share(A, B, e, ipp, si, di, 221:232)),
        "aig" => (c = E.reduced_blocks(A, B, ipy, ni, oi, 168:174, T, false), k = kai, nb = 7,
                  L = (E.group_map(Pai, ni, 168:174, T, false), E.group_map(Pai, oi, 168:174, T, false)), g = (ni, oi),
                  full = e -> E.ai_share(A, B, e, ipy, ni, oi, 168:174, false)))
end
share_from_blocks(d1, d2; soft = 1e-3) = (g1 = sum(sqrt.(d1 .^ 2 .+ soft^2)); g2 = sum(sqrt.(d2 .^ 2 .+ soft^2)); g1 / (g1 + g2))

rng = MersenneTwister(20261120)
rows = ["narrative,theta,logW_ref_full,logW_ref_reduced,crn_err,mc_err_mean,mc_err_sd,sec_per_eval,exact_maxdiff"]
for (lab, th) in thetas
    N = narr(th)
    for nar in ("sd", "aig")
        X = N[nar]
        md = 0.0                                                      # (1) exactness on 20 random paths
        for _ in 1:20
            e = randn(rng, 7, 240)
            s2 = share_from_blocks(X.L[1] * vec(e[X.g[1], :]), X.L[2] * vec(e[X.g[2], :]))
            md = max(md, abs(s2 - X.full(e)))
        end
        rf = wref(nar, lab)                                          # (2) accuracy
        rr = E.logW_pairs(X.c..., randn(rng, X.nb, 4000), randn(rng, X.nb, 4000), X.k)
        Uc = randn(MersenneTwister(20261117), X.nb, 2000)
        crn = E.logW_pairs(X.c..., Uc[:, 1:1000], Uc[:, 1001:2000], X.k)
        t0 = time(); mcv = [E.logW_pairs(X.c..., randn(rng, X.nb, 1000), randn(rng, X.nb, 1000), X.k) for _ in 1:20]; ts = (time() - t0) / 20
        push!(rows, @sprintf("%s,%s,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%.2e", nar, lab, rf, rr, crn - rf, mean(mcv) - rf, std(mcv), ts, md))
        @printf("[wr] %s %s exact maxdiff %.1e | ref full %.4f reduced %.4f | crn err %.4f | mc err %.4f sd %.4f | %.3fs/eval\n",
                nar, lab, md, rf, rr, crn - rf, mean(mcv) - rf, std(mcv), ts); flush(stdout)
    end
end
open(joinpath(@__DIR__, "w_reduced_check.csv"), "w") do io; foreach(r -> println(io, r), rows); end

# (3) sequential IS in the reduced space along the S/D chain
P = readdlm(joinpath(E.PACKAGE_ROOT, "output_sd_pt", "draws_seed1.csv"), ',', skipstart = 1)
seqrows = ["narrative,step,rejuvenated,logW_seq,logW_ref_reduced,err,ess,m"]
for nar in ("sd", "aig")
    mu = nothing; Sf = nothing
    for st in 1:200
        th = Float64.(P[1000 + st, 1:36]); X = narr(th)[nar]; nb2 = 2 * X.nb
        f(u) = (d1 = X.c[1] * u[1:X.nb]; d2 = X.c[2] * u[X.nb+1:end]; X.k(share_from_blocks(d1, d2)))
        rej = mu === nothing || st % REJ == 0
        if rej                                                       # rejuvenation: refit on new prior draws
            Z = randn(rng, nb2, 2000); lk = [f(Z[:, j]) for j in 1:2000]; w = exp.(lk .- maximum(lk)); w ./= sum(w)
            mu = Z * w; Sf = Symmetric((Z .- mu) * Diagonal(w) * (Z .- mu)') + 1e-6I
        end
        cS = cholesky(Sf).L; ldS = 2 * sum(log, diag(cS))
        Z = zeros(nb2, MSEQ); lq = zeros(MSEQ); lp = zeros(MSEQ); lk = zeros(MSEQ)
        for j in 1:MSEQ
            z = rand(rng) < ALPHA ? randn(rng, nb2) : mu .+ cS * randn(rng, nb2)
            Z[:, j] = z; lp[j] = -0.5 * sum(abs2, z)
            lq1 = log(ALPHA) - 0.5 * sum(abs2, z)
            v = cS \ (z .- mu); lq2 = log(1 - ALPHA) - 0.5 * sum(abs2, v) - 0.5 * ldS
            lq[j] = lse([lq1, lq2]); lk[j] = f(z)
        end
        lw = lp .- lq; est = lse(lw .+ lk) - log(MSEQ)              # unbiased IS estimate (both densities normalized)
        wn = exp.(lw .+ lk .- maximum(lw .+ lk)); ess = sum(wn)^2 / sum(abs2, wn)
        wk = exp.(lw .+ lk .- maximum(lw .+ lk)); wk ./= sum(wk)     # kernel-weighted moments for the next proposal
        mu = Z * wk; Sf = Symmetric((Z .- mu) * Diagonal(wk) * (Z .- mu)') + 1e-6I
        rr = E.logW_pairs(X.c..., randn(rng, X.nb, 2000), randn(rng, X.nb, 2000), X.k)
        push!(seqrows, @sprintf("%s,%d,%d,%.5f,%.5f,%.5f,%.1f,%d", nar, st, rej, est, rr, est - rr, ess, MSEQ))
        st % 25 == 0 && (@printf("[wr-seq] %s step %d est %.4f ref %.4f err %.4f ESS %.1f of %d\n", nar, st, est, rr, est - rr, ess, MSEQ); flush(stdout))
    end
end
open(joinpath(@__DIR__, "w_reduced_seq.csv"), "w") do io; foreach(r -> println(io, r), seqrows); end
println("==W REDUCED DONE==")
