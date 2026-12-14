# 2026-11-12: ELB sign prior (ELB) and ELB + inflation-response prior (E+I) on the FULL common sample, 1966Q1-2025Q4
# current-vintage data with 2020Q1-Q3 missing (same data, prior, BK check and missing-data likelihood as Updated, S/D and
# the full-sample Volcker run), so that Updated is the unrestricted counterpart. Kernel and IRF target as in
# run_elb_rwmh_2019_s66.jl: one-sided kernel, elb_scale 0.05, 2009Q1-2015Q4 (cols 173:200 on the 1966Q1 grid); E+I adds
# mp_irf_logprior on pinfobs, 12 quarters, sd 0.08, robs impact 0.25, target base_pinf of elb2019_mpirf.mat.
#   EF_SPEC = elb | ei
#   EF_JOB  = parity : log posterior on 1966Q1-2019Q4 (first 216 columns) at 5 draws of the 2019 BK chain c1, vs stored lp
#           = run    : one chain. EF_SEED, EF_CHAIN (start = a draw of the 2019 chain EF_CHAIN), EF_ADAPT (20000),
#                      EF_KEEP (200000), EF_THIN (50). Output julia_hmc/ELBNSPHMC/output_<spec>_full/draws_seed<seed>.csv
# Proposal: Gaussian with the covariance of the 2019 posterior draws (draws_<spec>sw_10k.csv), Robbins-Monro scale to 0.25.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles
const E = ELBNSPHMC
const U = normpath(joinpath(@__DIR__, ".."))
const SPEC = get(ENV, "EF_SPEC", "elb"); const JOB = get(ENV, "EF_JOB", "parity")
@assert SPEC in ("elb", "ei")
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
full = reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src])
dat(n) = KeyedArray(full[:, 1:n]; Variable = dst, Time = 1:n)
const ELBIDX = collect(173:200)
cfg = if SPEC == "elb"
    ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05)
else
    tgt = vec(matread(joinpath(@__DIR__, "elb2019_mpirf.mat"))["base_pinf"])[1:12]
    ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05,
              irf_prior = true, irf_obs = :pinfobs, irf_shock = :em, irf_target = collect(tgt), irf_sd = 0.08, irf_robs_target = 0.25)
end
model = load_sw07_model()
function post(th, d)
    ninf = (-Inf, (ll = -Inf, nsp = -Inf, irf = -Inf, nexp = -1))
    try
        lp = E._select_logprior(cfg)(th); isfinite(lp) || return ninf
        par = E._select_combine(cfg)(th); E.is_determinate(model, par) || return ninf
        r = E.differentiable_kalman_smoother_missing(model, d, par; config = cfg)
        nsp = E.elb_nsp_logprior(r, cfg); irf = E.mp_irf_logprior(r, cfg)
        em = findfirst(==(:em), r.shocks_axis); nexp = count(<(0), r.smoothed_shocks[em, ELBIDX])
        tot = lp + r.loglikelihood + nsp + irf
        return isfinite(tot) ? (tot, (ll = r.loglikelihood, nsp = nsp, irf = irf, nexp = nexp)) : ninf
    catch
        return ninf
    end
end
B = E.PACKAGE_ROOT
chainfile(c) = joinpath(B, "output_elb2019_$(SPEC)_rwmh_s66_sw_c$(c)", "rwmh_draws.csv")
if JOB == "parity"
    V = readdlm(chainfile(1), ','; header = true)[1]
    for i in (1, 2500, 5000, 7500, 10000)
        th = Float64.(V[i, 1:36]); lp, c = post(th, dat(216))
        @printf("[ef-parity %s] row %d stored lp %.6f new lp %.6f diff %.2e | ll %.3f nsp %.3f irf %.3f nexp %d\n", SPEC, i, V[i, 37], lp, lp - V[i, 37], c.ll, c.nsp, c.irf, c.nexp)
    end
    println("==EF PARITY DONE=="); exit()
end
const SEED = parse(Int, get(ENV, "EF_SEED", "1")); const CH = parse(Int, get(ENV, "EF_CHAIN", "1"))
const NAD = parse(Int, get(ENV, "EF_ADAPT", "20000")); const NKEEP = parse(Int, get(ENV, "EF_KEEP", "200000"))
const THIN = parse(Int, get(ENV, "EF_THIN", "50"))
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final")
Dr = readdlm(joinpath(S, "draws_$(SPEC)sw_10k.csv"), ','); hdr = String.(Dr[1, :])
jn = String.(readdlm(joinpath(B, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
Dd = Float64.(Dr[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
L = cholesky(Symmetric(cov(Dd))).L; d = 36
V = readdlm(get(ENV, "EF_START_CSV", chainfile(CH)), ','; header = true)[1]; θ = Float64.(V[end, 1:36]); rng = MersenneTwister(SEED)   # EF_START_CSV: resume from the last draw of an earlier full-sample chain
dobs = dat(240); lp, comp = post(θ, dobs)
@printf("[ef-rwmh %s] seed=%d start = last draw of 2019 chain c%d lp=%.3f ll=%.3f nsp=%.3f irf=%.3f nexp=%d\n", SPEC, SEED, CH, lp, comp.ll, comp.nsp, comp.irf, comp.nexp)
@assert isfinite(lp); flush(stdout)
outdir = joinpath(B, "output_$(SPEC)_full" * get(ENV, "EF_TAG", "")); mkpath(outdir)
logc = log(2.38^2 / d) + log(0.5); kept = Vector{Vector{Float64}}(); nacc = 0; nwin = 0; t0 = time()
for it in 1:(NAD + NKEEP)
    global θ, lp, comp, logc, nacc, nwin
    prop = θ .+ exp(logc / 2) .* (L * randn(rng, d)); lpp, cp = post(prop, dobs)
    acc = isfinite(lpp) && log(rand(rng)) < lpp - lp
    acc && (θ = prop; lp = lpp; comp = cp)
    if it <= NAD
        logc += (it^-0.6) * ((acc ? 1.0 : 0.0) - 0.25)
    else
        nacc += acc
        (it - NAD) % THIN == 0 && push!(kept, vcat(θ, lp, comp.ll, comp.nsp, comp.irf, comp.nexp))
    end
    nwin += acc
    if it % 1000 == 0
        @printf("[ef-rwmh %s] it %d (%s) acc %.3f scale %.3f lp %.2f ll %.2f nsp %.2f irf %.2f nexp %d %.0fs\n", SPEC, it,
                it <= NAD ? "adapt" : "keep", nwin / 1000, exp(logc / 2), lp, comp.ll, comp.nsp, comp.irf, comp.nexp, time() - t0)
        nwin = 0; flush(stdout)
    end
end
open(joinpath(outdir, "draws_seed$(SEED).csv"), "w") do io
    println(io, join(vcat(jn, ["lp", "ll", "nsp", "irf", "nexp"]), ","))
    for r in kept; println(io, join(r, ",")); end
end
@printf("[ef-rwmh %s] done: kept %d, acceptance %.3f, %.0fs ==EF RWMH DONE==\n", SPEC, length(kept), nacc / NKEEP, time() - t0)
