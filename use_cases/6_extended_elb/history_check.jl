# 2026-11-20: does the shock history matter for the narrative system priors? For each narrative (S/D share, AI-G share,
# AI-V sign, ELB sign) and both ways of scoring the kernel (at the shock path itself, "true", as in the pseudo-marginal S;
# or at the smoothed shocks, "plugin"), compute log W (before the data) and log S (after the data) when
#   full     : the whole history is drawn (eps ~ N(0, I) over 1966Q1-2025Q4, x_1 ~ N(0, P0)); for plugin, data are simulated
#              from that history with the observed missing pattern and smoothed;
#   winzero  : only the narrative's own shocks are drawn (shares: all 7 shocks at the dates that enter the window
#              statistic; signs: the policy shock at the restricted quarters); every other shock is zero, x_1 = 0;
#   winsmooth: as winzero, but every other shock is held at its smoothed value given the actual data.
# For S the same three versions use the simulation smoother given the actual data: full draws; window entries of the draws
# with the rest at zero; window entries with the rest at the smoothed shocks. Plugin S is K at the smoothed shocks.
# W for the plugin sign kernels (ELB 28 quarters, AI-V 2) uses the Gaussian law of the smoothed policy shocks (mean and
# covariance from NREP simulated data sets; they are linear in the Gaussian history) and the GHK orthant simulator.
# Theta: two Updated draws and two draws of each narrative's own posterior (AI-V: four Updated draws).
# ENV: HC_NW (20000) paths for true-kernel W, HC_NREP (4000) simulated data sets for plugin W, HC_M (1000) smoother draws.
# Output: history_check.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
for f in ("sim_smoother.jl", "sd_narrative.jl", "ai_narrative.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, ".."))
const NWP = parse(Int, get(ENV, "HC_NW", "20000")); const NREP = parse(Int, get(ENV, "HC_NREP", "4000")); const MS = parse(Int, get(ENV, "HC_M", "1000"))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
const D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
const PK = E.PACKAGE_ROOT
jn = String.(readdlm(joinpath(PK, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
Uraw = readdlm(joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"), ',')
hdr = String.(Uraw[1, :]); Ud = Float64.(Uraw[2:end, [findfirst(==(replace(n, r"^z_" => "")), hdr) for n in jn]])
upd(k) = Ud[round(Int, k * size(Ud, 1) / 5), :]
own(dir, file) = (P = readdlm(joinpath(PK, dir, file), ',', skipstart = 1); Float64.(P[div(size(P, 1), 2), 1:36]))
lse(v) = (m = maximum(v); isfinite(m) ? m + log(sum(exp.(v .- m))) : m)
lmean(v) = lse(v) - log(length(v))
logPhi(x) = logcdf(Normal(), x)

"State space, gains and smoothed shocks of the actual data at theta."
function setup(th)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
    A, B, C, dd, P0 = Float64.(A), Float64.(B), Float64.(C), Float64.(dd), Float64.(P0)
    masks = [BitVector(.!isnan.(view(dd, :, t))) for t in 1:size(dd, 2)]
    gs = E._gain_store(A, B, C, P0, masks)
    ehat = E._smoothed_shocks(gs, A, B, C, dd)
    return (A = A, B = B, C = C, dd = dd, P0 = P0, cP0 = cholesky(Symmetric(P0)).L, masks = masks, gs = gs, ehat = ehat, sv = sv, sh = sh,
            q = length(sh), T = size(dd, 2))
end
"Narratives at a setup: log kernel of a shock path, and the window mask (q x T) of the narrative's own shocks."
function narratives(S)
    q, T = S.q, S.T; em = findfirst(==(:em), S.sh)
    ipp = findfirst(==(:pinfobs), S.sv); si = [findfirst(==(s), S.sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), S.sh) for s in E.SD_DEMAND]
    ipy = findfirst(==(:dy), S.sv); ni = [findfirst(==(s), S.sh) for s in (:eb, :eqs)]; oi = setdiff(1:q, ni)
    wm(rows, cols) = (m = falses(q, T); m[rows, cols] .= true; m)
    return [
        ("sd",  e -> E._normal_logpdf_sd(E.sd_share(S.A, S.B, e, ipp, si, di, 221:232), 0.5, 0.02), wm(1:q, 217:232), false),
        ("aig", e -> E._normal_logpdf_sd(E.ai_share(S.A, S.B, e, ipy, ni, oi, 168:174, false), 0.625, 0.15), wm(1:q, 164:174), false),
        ("aiv", e -> sum(logPhi(e[em, t] / 0.05) for t in 56:57), wm(em:em, 56:57), true),
        ("elb", e -> sum(logPhi(e[em, t] / 0.05) for t in 173:200), wm(em:em, 173:200), true)]
end
"Shock path for a version: full, winzero or winsmooth (window entries drawn from N(0, 1))."
function path(S, mask, version, rng)
    if version == "full"
        return randn(rng, S.q, S.T), S.cP0 * randn(rng, size(S.A, 1))
    end
    e = version == "winzero" ? zeros(S.q, S.T) : copy(S.ehat)
    e[mask] .= randn(rng, count(mask))
    return e, zeros(size(S.A, 1))
end
"Simulate data from a shock path with the observed missing pattern and return the smoothed shocks."
function smooth_of(S, e, x1)
    x = x1; y = fill(NaN, size(S.dd))
    for t in 1:S.T
        t > 1 && (x = S.A * x + S.B * view(e, :, t)); yt = S.C * x
        for i in eachindex(yt); S.masks[t][i] && (y[i, t] = yt[i]); end
    end
    return E._smoothed_shocks(S.gs, S.A, S.B, S.C, y)
end
"log of E[prod_t Phi(z_t / s)], z ~ N(m, Sig): since Phi(z / s) = P(z + s eta > 0) with eta ~ N(0, 1), this is the orthant
probability P(x > 0), x ~ N(m, Sig + s^2 I), computed by the GHK simulator (R draws). Returns (log W, ESS of the GHK weights)."
function sign_W_ghk(m, Sig, rng; s = 0.05, R = 20_000)
    d = length(m); L = cholesky(Symmetric(Sig + s^2 * I)).L; lps = zeros(R); u = zeros(d)
    for r in 1:R
        lp = 0.0
        for i in 1:d
            a = (-m[i] - (i > 1 ? dot(view(L, i, 1:i-1), view(u, 1:i-1)) : 0.0)) / L[i, i]    # need u_i > a
            lq = logPhi(-a); lp += lq
            u[i] = -invlogcdf(Normal(), log(rand(rng)) + lq)                                   # u_i ~ N(0, 1) truncated to (a, Inf)
        end
        lps[r] = lp
    end
    w = exp.(lps .- maximum(lps))
    return lmean(lps), sum(w)^2 / sum(abs2, w)
end

rows = ["narrative,theta,scoring,version,logW,logS,logS_minus_logW,note"]
rec(nar, lab, sc, ver, lw, ls, note = "") = (push!(rows, @sprintf("%s,%s,%s,%s,%.5f,%.5f,%.5f,%s", nar, lab, sc, ver, lw, ls, ls - lw, note));
    @printf("[hc] %-3s %-6s %-6s %-9s logW %9.4f logS %9.4f S/W %9.4f %s\n", nar, lab, sc, ver, lw, ls, ls - lw, note); flush(stdout))
thsets = Dict("sd" => [("upd1", upd(1)), ("upd3", upd(3)), ("own1", own("output_sd_pt", "draws_seed1.csv")), ("own2", own("output_sd_pt", "draws_seed2.csv"))],
              "aig" => [("upd1", upd(1)), ("upd3", upd(3)), ("own1", own("output_ai_gfc", "draws_seed1.csv")), ("own2", own("output_ai_gfc", "draws_seed2.csv"))],
              "aiv" => [("upd1", upd(1)), ("upd2", upd(2)), ("upd3", upd(3)), ("upd4", upd(4))],
              "elb" => [("upd1", upd(1)), ("upd3", upd(3)), ("own1", own("output_elb_full_ext", "draws_seed20261131.csv")), ("own2", own("output_elb_full_ext", "draws_seed20261132.csv"))])
rng = MersenneTwister(20261120)
# validation of the importance sampler: 28 independent N(0,1) must give log 2^-28 = -19.4081
v = sign_W_ghk(zeros(28), Matrix(1.0I, 28, 28), rng)
@printf("[hc] GHK check: N(0, I_28) gives %.4f (exact %.4f), ESS %.0f\n", v[1], 28 * log(0.5), v[2])
for nar in ("sd", "aig", "aiv", "elb"), (lab, th) in thsets[nar]
    S = setup(th); nd = Dict(n[1] => n for n in narratives(S)); _, K, mask, issign = nd[nar]
    dr, _, _ = E.simulation_smoother_draws(S.A, S.B, S.C, S.P0, S.dd, MS, rng)
    # --- true scoring (kernel at the shock path): W and S under the three versions
    for ver in ("full", "winzero", "winsmooth")
        lw = issign ? count(mask) * log(0.5) : lmean([K(path(S, mask, ver, rng)[1]) for _ in 1:NWP])
        ls = if ver == "full"
            lmean([K(view(dr, :, :, j)) for j in 1:MS])
        else
            base = ver == "winzero" ? zeros(S.q, S.T) : S.ehat
            lmean([K(ifelse.(mask, view(dr, :, :, j), base)) for j in 1:MS])
        end
        rec(nar, lab, "true", ver, lw, ls, issign ? "W exact (independent window shocks)" : "")
    end
    # --- plugin scoring (kernel at the smoothed shocks): S is K at the smoothed shocks of the actual data
    lsp = K(S.ehat)
    for ver in ("full", "winzero", "winsmooth")
        if issign
            em = findfirst(==(:em), S.sh); qs = nar == "elb" ? (173:200) : (56:57)
            Z = reduce(hcat, [(p = path(S, mask, ver, rng); smooth_of(S, p[1], p[2])[em, qs]) for _ in 1:NREP])
            lw, ess = sign_W_ghk(vec(mean(Z; dims = 2)), cov(Z; dims = 2), rng)
            rec(nar, lab, "plugin", ver, lw, lsp, @sprintf("GHK ESS %.0f; Gaussian law from %d data sets", ess, NREP))
        else
            lw = lmean([(p = path(S, mask, ver, rng); K(smooth_of(S, p[1], p[2]))) for _ in 1:NREP])
            rec(nar, lab, "plugin", ver, lw, lsp, @sprintf("MC %d simulated data sets", NREP))
        end
    end
end
open(joinpath(@__DIR__, "history_check.csv"), "w") do io; foreach(r -> println(io, r), rows); end
println("==HISTORY CHECK DONE==")
