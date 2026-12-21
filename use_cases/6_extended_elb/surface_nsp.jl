# 2026-12-14: posterior surfaces that illustrate how narrative system priors identify monetary transmission (inspired by
# the posterior-geometry figures of Farkas and Tatar). Plane through three points of the 36-dimensional parameter space on
# the 1966Q1-2025Q4 data: A = the mode of the Updated posterior (m66_from_upd66_mode), B = the second local mode
# (m66_from_second_mode_orig), C = the posterior mean of E+I (steep Phillips curve). theta(s, t) = A + s (B - A) + t (C - A)
# on a grid of s, t in [-0.3, 1.3]. At each point: log likelihood, Julia SW07 log prior, the narrative terms (IRF prior of
# Section 4, ELB sign kernel at the smoothed shocks, E+I = ELB + inflation-response prior, S/D = log S with 200 simulation-
# smoother draws of fixed random numbers minus log W by the reduced pair estimator with fixed draws), SR12 and kappa.
# Constant normalizing terms (2^-28, the IRF-kernel averages) are left out; the figure shows each surface relative to its
# maximum. Indeterminate or infeasible points are NaN. ENV: SF_N (41). Output: surface_nsp.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
for f in ("sim_smoother.jl", "sd_narrative.jl", "w_reduced.jl", "ident_tools.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, "..")); const T2 = joinpath(U, "1_irf_matching", "twomode")
const NG = parse(Int, get(ENV, "SF_N", "41"))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
model = load_sw07_model(); cfg0 = ELBConfig(presample_periods = 4)
const ELBIDX = collect(173:200)
tgt = vec(matread(joinpath(@__DIR__, "elb2019_mpirf.mat"))["base_pinf"])[1:12]
cfgI = ELBConfig(elb_indices = ELBIDX, presample_periods = 4, kernel = :onesided, elb_scale = 0.05, irf_prior = true, irf_obs = :pinfobs,
                 irf_shock = :em, irf_target = collect(tgt), irf_sd = 0.08, irf_robs_target = 0.25)
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
tg = matread(joinpath(U, "1_irf_matching", "output", "hf_irfs.mat")); H = Int(tg["H"]); tm = tg["irf_var_mean"][:, 1:H]; ts = tg["irf_var_std"][:, 1:H]
theta_of(f) = (m = matread(joinpath(T2, f)); nm = vec(String.(m["parameter_names"])); x = vec(m["xparam1"]);
               [x[findfirst(==(replace(n, r"^z_" => "")), nm)] for n in jn])
A = theta_of("m66_from_upd66_mode.mat"); B = theta_of("m66_from_second_mode_orig.mat"); C = theta_of("ei66_mean_start.mat")
U1 = randn(MersenneTwister(1), 12, 2000); U2 = randn(MersenneTwister(2), 12, 2000)
ksd(x) = E._normal_logpdf_sd(x, 0.5, 0.02)
ip_tp = findfirst(==("cprobp"), jn); ip_fc = findfirst(==("cfc"), jn)

function point(th)
    lp = E._select_logprior(cfgI)(th); isfinite(lp) || return nothing
    par = E._select_combine(cfgI)(th); E.is_determinate(model, par) || return nothing
    r = E.differentiable_kalman_smoother_missing(model, D, par; config = cfgI)
    ll = r.loglikelihood; elb = E.elb_nsp_logprior(r, cfgI); ei = elb + E.mp_irf_logprior(r, cfgI)
    irf = E.irf_canova_logk(th, model, D, cfg0, tm, ts)
    _, cS = E.logposterior_sd(th, D, model, cfg0; mode = :pm, tau = 0.02, M = 200, rng = MersenneTwister(7))
    Am, Bm, Cm, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, E._select_combine(cfg0)(th), D, cfg0)
    ipp = findfirst(==(:pinfobs), sv); si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    c1, c2 = E.reduced_blocks(Float64.(Am), Float64.(Bm), ipp, si, di, 221:232, 240, false)
    lW = E.logW_pairs_stream(c1, c2, U1, U2, ksd, ksd(0.5))
    sr = E.sr12(th, model, D, cfg0); kap = E.kappa_kimball(th[ip_tp], th[ip_fc])
    return (ll = ll, lp = lp, irf = irf, elb = elb, ei = ei, sd = cS.logS - lW, sr = sr, kap = kap, tp = th[ip_tp])
end
for (lab, th) in (("A", A), ("B", B), ("C", C))
    p = point(th)
    @printf("[surf] %s: ll %.3f julia lp %.3f irf %.3f elb %.3f ei %.3f sd %.3f SR12 %.2f kappa %.4f thp %.3f\n", lab, p.ll, p.lp, p.irf, p.elb, p.ei, p.sd, p.sr, p.kap, p.tp)
end
flush(stdout)
grid = range(-0.3, 1.3; length = NG)
io = open(joinpath(@__DIR__, "surface_nsp.csv"), "w"); println(io, "s,t,ll,lp,irf,elb,ei,sd,sr12,kappa,cprobp")
t0 = time(); nbad = 0
for (i, s) in enumerate(grid), t in grid
    th = A .+ s .* (B .- A) .+ t .* (C .- A)
    p = try point(th) catch; nothing end
    if p === nothing
        global nbad += 1; @printf(io, "%.4f,%.4f,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,%.5f\n", s, t, th[ip_tp])
    else
        @printf(io, "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.6f,%.5f\n", s, t, p.ll, p.lp, p.irf, p.elb, p.ei, p.sd, p.sr, p.kap, p.tp)
    end
    flush(io)
    i % 5 == 0 && t == last(grid) && (@printf("[surf] row %d/%d, %d infeasible, %.0fs\n", i, NG, nbad, time() - t0); flush(stdout))
end
close(io); println("==SURFACE DONE==")
