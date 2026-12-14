# targeted_w_elb_summary.jl (2026-11-22): consequences of the exact plug-in W (targeted_w_elb.csv) for the ELB and E+I
# columns, which divide by 2^-28. The correctly normalized posterior is the table posterior times 2^-28 / W(theta), so
# the subsampled posterior draws reweighted by w = exp(28 log(1/2) - log W) represent it; the log MDD changes by
# log mean(w) over the posterior. Reports log W by set, the ESS of w, the largest change of a posterior mean (in
# posterior sd, on the same subsample) and the MDD correction. Output: targeted_w_elb_summary.csv.
using DelimitedFiles, Statistics, Printf
const U = normpath(joinpath(@__DIR__, "..")); S6 = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final")
X, h = readdlm(joinpath(@__DIR__, "targeted_w_elb.csv"), ','; header = true); h = vec(String.(h)); col(n) = findfirst(==(n), h)
st = String.(X[:, col("set")]); ix = Int.(X[:, col("index")]); lw = Float64.(X[:, col("logW_elb")]); lwv = Float64.(X[:, col("logW_aiv")])
lse(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
out = ["set,n,logW_mean,logW_sd,logW_min,logW_max,logW_minus_2pow28_mean,ess_frac,max_abs_mean_shift_sd,param,logmdd_correction,logW_aiv_plugin_mean,logW_aiv_plugin_maxdev"]
files = Dict("elb" => "draws_elb66_full.csv", "ei" => "draws_ei66_full.csv", "upd" => joinpath("p6_2026-10-30", "stageC", "draws_upd66_10k.csv"))
for s in ("elb", "ei", "upd")
    m = st .== s; n = sum(m); l = lw[m]; d = 28 * log(0.5) .- l
    w = exp.(d .- maximum(d)); w ./= sum(w); ess = 1 / sum(abs2, w) / n
    P, hp = readdlm(joinpath(S6, files[s]), ','; header = true); P = Float64.(P[ix[m], :])
    shifts = [(sum(w .* P[:, j]) - mean(P[:, j])) / std(P[:, j]) for j in 1:size(P, 2)]; k = argmax(abs.(shifts))
    corr = lse(d) - log(n)
    push!(out, @sprintf("%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%.4f,%.4f,%.4f", s, n, mean(l), std(l), minimum(l), maximum(l), mean(l) - 28 * log(0.5),
          ess, abs(shifts[k]), hp[k], corr, mean(lwv[m]), maximum(abs.(lwv[m] .- 2 * log(0.5)))))
    println(out[end])
end
open(joinpath(@__DIR__, "targeted_w_elb_summary.csv"), "w") do io; foreach(r -> println(io, r), out); end
