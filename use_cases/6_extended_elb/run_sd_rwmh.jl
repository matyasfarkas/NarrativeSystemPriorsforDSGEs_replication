# 2026-11-09: posterior of the SW07 model with the supply-demand narrative prior (2021-2023 supply share ~ N(0.5, tau)),
# 1966Q1-2025Q4 with 2020Q1-Q3 missing, joint normalization (no W(theta)), by random-walk Metropolis.
#   SD_MODE = plugin : kernel at the smoothed shocks (deterministic target)
#   SD_MODE = pm     : pseudo-marginal; log S_hat_M from M simulation-smoother draws (Durbin-Koopman 2002). The estimate at
#                      the current point is stored and reused, never recomputed, so the chain targets the exact posterior
#                      (Andrieu and Roberts 2009).
# Proposal: N(0, c^2 Sigma), Sigma = covariance of the Updated 1966-2025 posterior draws (draws_upd66_10k.csv); during the
# adaptive phase only the scale c adapts (Robbins-Monro, target acceptance 0.25); kept draws use the frozen scale.
# ENV: SD_MODE, SD_M (default 50), SD_TAU (0.02), SD_SEED, SD_START_ROW (row of draws_upd66_10k.csv; 0 = Dynare S/D mode),
#      SD_ADAPT (5000), SD_KEEP (40000), SD_THIN (10), SD_TAG. Output: output_sd_<mode><tag>/draws.csv (theta, lp, logS, share).
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl"))
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sd_narrative.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
const MODE = Symbol(get(ENV, "SD_MODE", "pm")); const M = parse(Int, get(ENV, "SD_M", "50"))
const TAU = parse(Float64, get(ENV, "SD_TAU", "0.02")); const SEED = parse(Int, get(ENV, "SD_SEED", "1"))
const ROW = parse(Int, get(ENV, "SD_START_ROW", "0")); const NAD = parse(Int, get(ENV, "SD_ADAPT", "5000"))
const NKEEP = parse(Int, get(ENV, "SD_KEEP", "40000")); const THIN = parse(Int, get(ENV, "SD_THIN", "10"))
const TAG = get(ENV, "SD_TAG", "")
@assert MODE in (:plugin, :pm, :none)

raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
Uraw = readdlm(joinpath(S, "draws_upd66_10k.csv"), ','); hdr = String.(Uraw[1, :])
Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
Σ = cov(Ud); L = cholesky(Symmetric(Σ)).L; d = 36
θ = if ROW == 0
    t = readdlm(joinpath(S, "point_sdsw_A_tau0.02.csv"), ','); dd = Dict(String(t[i, 1]) => Float64(t[i, 2]) for i in 1:size(t, 1))
    [dd[replace(n, r"^z_" => "")] for n in jn]
else
    Ud[ROW, :]
end
rng = MersenneTwister(SEED)
post(th) = E.logposterior_sd(th, dobs, model, cfg; mode = MODE, tau = TAU, M = M, rng = rng)
lp, comp = post(θ)
@printf("[sd-rwmh] mode=%s M=%d tau=%.3f seed=%d start row %d lp=%.3f share=%.4f logS=%.4f\n", MODE, M, TAU, SEED, ROW, lp, comp.share, comp.logS)
@assert isfinite(lp); flush(stdout)
outdir = joinpath(E.PACKAGE_ROOT, "output_sd_$(MODE)$(TAG)"); mkpath(outdir)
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
        (it - NAD) % THIN == 0 && push!(kept, vcat(θ, lp, comp.logS, comp.share))
    end
    nwin += acc
    if it % 1000 == 0
        @printf("[sd-rwmh] it %d (%s) acc(last 1000) %.3f scale %.3f lp %.2f share %.4f  %.0fs\n", it, it <= NAD ? "adapt" : "keep",
                nwin / 1000, exp(logc / 2), lp, comp.share, time() - t0)
        nwin = 0; flush(stdout)
    end
end
open(joinpath(outdir, "draws_seed$(SEED).csv"), "w") do io
    println(io, join(vcat(jn, ["lp", "logS", "share"]), ","))
    for r in kept; println(io, join(r, ",")); end
end
@printf("[sd-rwmh] done: kept %d, acceptance %.3f, %.0fs ==SD RWMH DONE==\n", length(kept), nacc / NKEEP, time() - t0)
