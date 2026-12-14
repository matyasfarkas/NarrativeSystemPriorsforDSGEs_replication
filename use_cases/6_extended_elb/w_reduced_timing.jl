# 2026-11-20: time per evaluation at one S/D posterior draw: log posterior with S (M = 50 smoother draws), full-dimension
# W over 1,000 fixed paths (as run_sd_rwmh_pt.jl), and the reduced pair estimator including the block maps (N = 1,000 and 4,000).
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles
const E = ELBNSPHMC
for f in ("sim_smoother.jl", "sd_narrative.jl", "w_reduced.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model(); rng = MersenneTwister(1)
th = Float64.(readdlm(joinpath(E.PACKAGE_ROOT, "output_sd_pt", "draws_seed1.csv"), ',', skipstart = 1)[2000, 1:36])
EF = randn(MersenneTwister(20261117), 7, 240, 1000); U1 = randn(MersenneTwister(1), 12, 4000); U2 = randn(MersenneTwister(2), 12, 4000)
k(x) = E._normal_logpdf_sd(x, 0.5, 0.02)
function wfull(th)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    ip = findfirst(==(:pinfobs), sv); si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    lk = [k(E.sd_share(A, B, view(EF, :, :, j), ip, si, di, 221:232)) for j in 1:1000]; m = maximum(lk); m + log(mean(exp.(lk .- m)))
end
function wred(th, n)
    par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, opts, si_ = E._solution_matrices_missing(model, par, D, cfg)
    ip = findfirst(==(:pinfobs), sv); si = [findfirst(==(s), sh) for s in E.SD_SUPPLY]; di = [findfirst(==(s), sh) for s in E.SD_DEMAND]
    c1, c2 = E.reduced_blocks(Float64.(A), Float64.(B), ip, si, di, 221:232, 240, false)
    E.logW_pairs(c1, c2, view(U1, :, 1:n), view(U2, :, 1:n), k)
end
lpost(th) = E.logposterior_sd(th, D, model, cfg; mode = :pm, tau = 0.02, M = 50, rng = rng)[1]
for f in (lpost, wfull, th -> wred(th, 1000), th -> wred(th, 4000)); f(th); end      # compile
tm(f) = (t0 = time(); for _ in 1:20; f(th); end; (time() - t0) / 20)
@printf("[timing] log posterior with S (M=50): %.3fs | W full 1,000 fixed paths: %.3fs | W reduced N=1,000: %.4fs | N=4,000: %.4fs\n",
        tm(lpost), tm(wfull), tm(th -> wred(th, 1000)), tm(th -> wred(th, 4000)))
@printf("[timing] log W full %.4f reduced N=1,000 %.4f N=4,000 %.4f\n", wfull(th), wred(th, 1000), wred(th, 4000))
