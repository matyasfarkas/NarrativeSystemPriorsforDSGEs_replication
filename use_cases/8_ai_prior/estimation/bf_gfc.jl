# 2026-11-18: cross-check of the AI-G log MDD by the identity m_G / m_Upd = E_{post Upd}[S(theta) / W(theta)] (the narrative
# is the only difference between the two posteriors' kernels; same Julia prior). S by M = 200 simulation-smoother draws,
# W over the 1,000 fixed paths of run_ai_rwmh_pt.jl (seed 20261117); 400 Updated draws.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles, Distributions
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "sim_smoother.jl")); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ai_narrative.jl"))
const U = normpath(joinpath(@__DIR__, "..", ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
dobs = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
R = readdlm(joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC", "draws_upd66_10k.csv"), ','); h = String.(R[1, :])
Ud = Float64.(R[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
WIN = 168:174; CENTER = 0.625; TAU = 0.15
logK(s) = -log(TAU) - 0.5 * log(2pi) - 0.5 * ((s - CENTER) / TAU)^2
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
rng = MersenneTwister(5); EFIX = nothing; r = Float64[]; lS = Float64[]; lW = Float64[]
for i in round.(Int, range(1, size(Ud, 1); length = 400))
    global EFIX
    par = E._select_combine(cfg)(Ud[i, :]); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, dobs, cfg)
    P0 = E._initial_covariance(model, par, A, B, cfg, opts, si_)
    EFIX === nothing && (EFIX = randn(MersenneTwister(20261117), length(sh), 240, 1000))
    ip = findfirst(==(:dy), sv); ni = [findfirst(==(s), sh) for s in (:eb, :eqs)]; oi = setdiff(1:length(sh), ni)
    dr, _, _ = E.simulation_smoother_draws(Float64.(A), Float64.(B), Float64.(C), Float64.(P0), Float64.(dd), 200, rng)
    s = lse([logK(E.ai_share(A, B, view(dr, :, :, j), ip, ni, oi, WIN, false)) for j in 1:200]) - log(200)
    w = lse([logK(E.ai_share(A, B, view(EFIX, :, :, j), ip, ni, oi, WIN, false)) for j in 1:1000]) - log(1000)
    push!(lS, s); push!(lW, w); push!(r, s - w)
end
@printf("log S mean %.3f sd %.3f; log W mean %.3f sd %.3f; corr %.2f\n", mean(lS), std(lS), mean(lW), std(lW), cor(lS, lW))
@printf("log E_postUpd[S/W] = %.3f  (bootstrap sd %.3f)\n", lse(r) - log(length(r)), std([(b = rand(rng, r, length(r)); lse(b) - log(length(b))) for _ in 1:500]))
