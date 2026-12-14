# targeted_w_rstar_summary.jl (2026-11-22): what normalizing the r* kernel at each theta would do. The table's r*
# posterior is pi0 L K (no W); the normalized one is pi0 L K / W, so the subsampled r* draws reweighted by 1 / W(theta)
# (targeted_w_rstar.csv, closed form, burn-in version) represent it. Reports log W across the draws, the ESS of the
# weights, the largest change of a posterior mean (posterior sd) and the term log E[1 / W] that the normalization adds
# to the log MDD. Output: targeted_w_rstar_summary.csv.
using DelimitedFiles, Statistics, Printf
S = joinpath(@__DIR__, "..", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
X, h = readdlm(joinpath(@__DIR__, "targeted_w_rstar.csv"), ','; header = true); h = vec(String.(h)); c(n) = findfirst(==(n), h)
ix = Int.(X[:, c("draw")]); lw = Float64.(X[:, c("logW_burnin")]); l0 = Float64.(X[:, c("logW_stationary")]); lk = Float64.(X[:, c("logK")])
P, hp = readdlm(joinpath(S, "draws_rstar66_10k.csv"), ','; header = true); P = Float64.(P[ix, :]); hp = vec(String.(hp))
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
out = ["version,n,logW_mean,logW_sd,logW_min,logW_max,ess_frac,max_abs_mean_shift_sd,param,shift_cprobp_sd,shift_z_rstar_sd,log_E_inv_W,logK_minus_logW_mean,kernel_check_maxdiff"]
for (lab, l) in (("burnin", lw), ("stationary", l0))
    d = -l; w = exp.(d .- maximum(d)); w ./= sum(w); ess = 1 / sum(abs2, w) / length(w)
    sh = [(sum(w .* P[:, j]) - mean(P[:, j])) / std(P[:, j]) for j in 1:size(P, 2)]; k = argmax(abs.(sh))
    push!(out, @sprintf("%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%.4f,%.4f,%.4f,%.4f,%.2e", lab, length(l), mean(l), std(l), minimum(l), maximum(l), ess, abs(sh[k]), hp[k],
          sh[findfirst(==("cprobp"), hp)], sh[findfirst(==("z_rstar"), hp)], lse(d) - log(length(d)), mean(lk .- l),
          maximum(abs.(lk .- Float64.(X[:, c("logK_prod")])))))
    println(out[end])
end
open(joinpath(@__DIR__, "targeted_w_rstar_summary.csv"), "w") do io; foreach(r -> println(io, r), out); end
