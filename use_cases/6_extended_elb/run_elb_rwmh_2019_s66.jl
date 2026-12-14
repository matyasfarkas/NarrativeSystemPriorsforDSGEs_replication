# COMMON-SAMPLE (1966Q1-2019Q4) ELB / ELB+IRF posterior by adaptive random-walk Metropolis, 2026-10-14.
# Why not NUTS: on this sample the posterior sits at the sigma_c = 0.25 prior bound next to a region with
# no first-order solution; NUTS diverged on 99% (ta 0.6) and 73% (ta 0.95) of iterations
# (cross_validation_ledger.md). RWMH rejects proposals there instead of diverging.
# Target = ELBNSPHMC.logposterior (same prior, likelihood and kernel as run_elb_hmc_2019_s66.jl /
# run_elb_irf_2019_s66.jl): data cols 47:262 (1966Q1-2019Q4), presample 4, elb_indices GFC .- 46.
#   NSP_RWMH_SPEC  = elb | ei
#   NSP_RWMH_ADAPT = adaptive iterations (default 20000), NSP_RWMH_KEEP = kept iterations (default 60000),
#   NSP_RWMH_THIN  = store every k-th kept draw (default 10), NSP_RWMH_TAG = output suffix
# Proposal: Gaussian, covariance adapted from the chain history (Haario et al. 2001) during the adaptive
# phase with a Robbins-Monro scale targeting acceptance 0.234; frozen afterwards (kept draws are exact MH).
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, MCMCChains
const E = ELBNSPHMC

const SPEC  = get(ENV, "NSP_RWMH_SPEC", "elb")
const NAD   = parse(Int, get(ENV, "NSP_RWMH_ADAPT", "20000"))
const NKEEP = parse(Int, get(ENV, "NSP_RWMH_KEEP", "60000"))
const THIN  = parse(Int, get(ENV, "NSP_RWMH_THIN", "10"))
const TAG   = get(ENV, "NSP_RWMH_TAG", "")
const PRINT = parse(Int, get(ENV, "NSP_RWMH_PRINT", "1"))   # progress line every PRINT iterations (flushed)
@assert SPEC in ("elb", "ei")

const S66 = 47; const TEND = 262; const GFC_ELB = collect(219:246)
cfg = if SPEC == "elb"
    ELBConfig(elb_indices = GFC_ELB .- 46, presample_periods = 4, kernel = :onesided, elb_scale = 0.05)
else
    tgt = vec(matread(joinpath(@__DIR__, "elb2019_mpirf.mat"))["base_pinf"])[1:12]
    ELBConfig(elb_indices = GFC_ELB .- 46, presample_periods = 4, kernel = :onesided, elb_scale = 0.05,
              irf_prior = true, irf_obs = :pinfobs, irf_shock = :em,
              irf_target = collect(tgt), irf_sd = 0.08, irf_robs_target = 0.25)
end

data_full = load_sw07_data(cfg)
vars = collect(AxisKeys.axiskeys(data_full, 1))
let raw = matread(E.default_data_path())
    @assert data_full(:dy)[S66] == vec(raw["dy"])[75] && data_full(:robs)[S66] == vec(raw["robs"])[75]
end
data = KeyedArray(Matrix(data_full)[:, S66:TEND]; Variable = vars, Time = 1:(TEND - S66 + 1))
dobs = data(cfg.observables)
model = load_sw07_model()
lpost(th) = E.logposterior(th, dobs, model, cfg)   # -Inf outside support / no solution (try-caught)

pkg = E.PACKAGE_ROOT
θ = vec(matread(joinpath(pkg, "output_mode", "elb66_corner_chainmean.mat"))["xparam1_mode"])
# NSP_RWMH_INIT_CSV + NSP_RWMH_INIT_ROW: start at row k of an earlier rwmh_draws.csv (dispersed starts for multi-chain Rhat)
if haskey(ENV, "NSP_RWMH_INIT_CSV")
    θ = vec(Float64.(readdlm(ENV["NSP_RWMH_INIT_CSV"], ',', skipstart = 1)[parse(Int, ENV["NSP_RWMH_INIT_ROW"]), 1:36]))
    println("[rwmh] start = row ", ENV["NSP_RWMH_INIT_ROW"], " of ", ENV["NSP_RWMH_INIT_CSV"])
end
names = String.(readdlm(joinpath(pkg, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
@assert length(θ) == 36 && length(names) == 36
# initial proposal scale: marginal sds of the (divergent) ta95 trial chain, floored
tr = readdlm(joinpath(pkg, "output_elb2019_onesided_toy_s66_ta95trial", "hmc_chains.csv"), ',', skipstart = 1)
sd0 = max.(vec(std(Float64.(tr[:, 3:38]); dims = 1)), 1e-3)

outdir = joinpath(pkg, "output_elb2019_$(SPEC)_rwmh_s66" * TAG); mkpath(outdir)
Random.seed!(parse(Int, get(ENV, "NSP_RWMH_SEED", "20261014")))
d = 36
t0 = time(); lp = lpost(θ); tev = time() - t0
@printf("[rwmh] spec=%s  T=%d  start lp=%.3f (sigc=%.4f h=%.4f)  one eval %.3fs  adapt=%d keep=%d thin=%d\n",
        SPEC, size(dobs, 2), lp, θ[18], θ[19], tev, NAD, NKEEP, THIN)
@assert isfinite(lp)
flush(stdout)

Σ = Matrix(Diagonal(sd0 .^ 2)); L = cholesky(Symmetric(Σ)).L
logs = log(2.38^2 / d)
# NSP_RWMH_PROPCOV: fixed proposal covariance (e.g. pooled from earlier chains); then only the scale adapts
const FIXCOV = haskey(ENV, "NSP_RWMH_PROPCOV")
if FIXCOV
    Σ = Matrix(Symmetric(matread(ENV["NSP_RWMH_PROPCOV"])["propcov"])); L = cholesky(Symmetric(Σ)).L
    println("[rwmh] fixed proposal covariance from ", ENV["NSP_RWMH_PROPCOV"]); flush(stdout)
end
hist_sum = zeros(d); hist_out = zeros(d, d); nh = 0          # running moments for covariance adaptation
draws = Matrix{Float64}(undef, 0, d + 1)
kept = Vector{Vector{Float64}}(); keptlp = Float64[]
nacc = 0; nacc_win = 0; ninf = 0
ntot = NAD + NKEEP
for it in 1:ntot
    global θ, lp, Σ, L, logs, hist_sum, hist_out, nh, nacc, nacc_win, ninf
    prop = θ .+ exp(logs / 2) .* (L * randn(d))
    lpp = lpost(prop)
    isfinite(lpp) || (ninf += 1)
    a = (isfinite(lpp) && log(rand()) < lpp - lp)
    if a; θ = prop; lp = lpp; nacc += 1; nacc_win += 1; end
    if it <= NAD
        logs += (it^-0.6) * ((a ? 1.0 : 0.0) - 0.234)              # Robbins-Monro scale
        if it > 500 && !FIXCOV
            nh += 1; hist_sum .+= θ; hist_out .+= θ * θ'
        end
        if !FIXCOV && it > 1000 && it % 200 == 0
            m = hist_sum ./ nh; C = hist_out ./ nh .- m * m'
            Σ = Symmetric(C + 1e-8 * I + 1e-6 * Diagonal(sd0 .^ 2))
            L = cholesky(Σ).L
        end
    else
        if (it - NAD) % THIN == 0
            push!(kept, copy(θ)); push!(keptlp, lp)
        end
    end
    (it % PRINT == 0 || it == ntot) && @printf("[rwmh %s] it %d/%d %s lp=%.3f acc=%.3f accwin=%.3f scale=%.4f inf=%d sigc=%.4f h=%.4f thp=%.4f el=%.0fs\n",
            SPEC, it, ntot, it <= NAD ? "adapt" : "keep", lp, nacc / it, nacc_win / ((it - 1) % 500 + 1), exp(logs / 2),
            ninf, θ[18], θ[19], θ[22], time() - t0)
    it % 500 == 0 && (nacc_win = 0)
    flush(stdout)
end

X = reduce(hcat, kept)'                                       # n_kept x 36
writedlm(joinpath(outdir, "rwmh_draws.csv"), vcat(permutedims(vcat(names, "lp")), hcat(X, keptlp)), ',')
writedlm(joinpath(outdir, "posterior_parameter_means.csv"),
         vcat(["parameter" "mean"], hcat(names, vec(mean(X; dims = 1)))), ',')
ch = Chains(reshape(Matrix(X), size(X, 1), d, 1), Symbol.(names))
es = ess_rhat(ch)
open(joinpath(outdir, "rwmh_summary.txt"), "w") do io
    @printf(io, "spec=%s kept=%d thin=%d final_scale=%.4f acc_overall=%.4f inf_proposals=%d wall=%.0fs\n",
            SPEC, size(X, 1), THIN, exp(logs / 2), nacc / ntot, ninf, time() - t0)
    show(io, MIME("text/plain"), es); println(io)
    show(io, MIME("text/plain"), summarystats(ch)); println(io)
end
matwrite(joinpath(outdir, "rwmh_export.mat"), Dict("draws" => Matrix(X), "lp" => keptlp, "names" => names,
         "proposal_cov" => Matrix(Σ) .* exp(logs)))
println("==RWMH DONE== $(outdir)")
