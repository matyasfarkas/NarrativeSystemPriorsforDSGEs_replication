# targeted_w_timing.jl (2026-11-22): seconds per evaluation, at one posterior draw of each share narrative, of the parts
# of a chain iteration: the log posterior with S (M = 50 simulation-smoother draws), W by 1,000 fixed full paths (the
# production estimator) and W by the exact reduction (streaming pair average, N = 1,000 and 4,000, block maps included).
# Output: targeted_w_timing.csv.
using ELBNSPHMC, MAT, AxisKeys, Statistics, LinearAlgebra, Printf, Random, DelimitedFiles
const E = ELBNSPHMC
for f in ("sim_smoother.jl", "sd_narrative.jl", "ai_narrative.jl", "w_reduced.jl"); Base.include(E, joinpath(E.PACKAGE_ROOT, "src", f)); end
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model(); rng = MersenneTwister(1)
EF = randn(MersenneTwister(20261117), 7, 240, 1000)
rows = ["narrative,t_logpost_S,t_W_full1000,t_W_red1000,t_W_red4000,iter_prod,iter_red1000,iter_red4000"]
for (nar, dir, ip_, g, win, cen, tau) in (("sd", "output_sd_pt", :pinfobs, nothing, 221:232, 0.5, 0.02), ("aig", "output_ai_gfc", :dy, (:eb, :eqs), 168:174, 0.625, 0.15))
    th = Float64.(readdlm(joinpath(E.PACKAGE_ROOT, dir, "draws_seed1.csv"), ',', skipstart = 1)[2000, 1:36])
    lk(x) = E._normal_logpdf_sd(x, cen, tau)
    function sol(th)
        par = E._select_combine(cfg)(th); A, B, C, dd, obs, sv, sh, o, s_ = E._solution_matrices_missing(model, par, D, cfg)
        ip = findfirst(==(ip_), sv)
        g1 = g === nothing ? [findfirst(==(s), sh) for s in E.SD_SUPPLY] : [findfirst(==(s), sh) for s in g]
        g2 = g === nothing ? [findfirst(==(s), sh) for s in E.SD_DEMAND] : setdiff(1:length(sh), g1)
        return Float64.(A), Float64.(B), ip, g1, g2
    end
    share(A, B, e, ip, g1, g2) = g === nothing ? E.sd_share(A, B, e, ip, g1, g2, win) : E.ai_share(A, B, e, ip, g1, g2, win, false)
    function wfull(th)
        A, B, ip, g1, g2 = sol(th); v = [lk(share(A, B, view(EF, :, :, j), ip, g1, g2)) for j in 1:1000]; m = maximum(v); m + log(mean(exp.(v .- m)))
    end
    U1 = randn(MersenneTwister(1), length(win), 4000); U2 = randn(MersenneTwister(2), length(win), 4000)
    function wred(th, n)
        A, B, ip, g1, g2 = sol(th); c1, c2 = E.reduced_blocks(A, B, ip, g1, g2, win, 240, false)
        return E.logW_pairs_stream(c1, c2, view(U1, :, 1:n), view(U2, :, 1:n), lk, lk(cen))
    end
    lpost(th) = E.logposterior_sd(th, D, model, cfg; mode = :pm, tau = 0.02, M = 50, rng = rng)[1]   # same cost for both narratives (S by 50 smoother draws)
    fs = (lpost, wfull, t -> wred(t, 1000), t -> wred(t, 4000)); foreach(f -> f(th), fs)     # compile
    tm(f) = (t0 = time(); for _ in 1:20; f(th); end; (time() - t0) / 20)
    t = [tm(f) for f in fs]
    push!(rows, @sprintf("%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f", nar, t..., t[1] + t[2], t[1] + t[3], t[1] + t[4]))
    @printf("[timing] %s: log posterior with S %.3fs | W full 1,000 paths %.3fs | W reduced N=1,000 %.4fs, N=4,000 %.4fs | iteration %.3fs -> %.3fs (N=1,000), %.3fs (N=4,000)\n",
            nar, t..., t[1] + t[2], t[1] + t[3], t[1] + t[4]); flush(stdout)
end
open(joinpath(@__DIR__, "targeted_w_timing.csv"), "w") do io; foreach(r -> println(io, r), rows); end
