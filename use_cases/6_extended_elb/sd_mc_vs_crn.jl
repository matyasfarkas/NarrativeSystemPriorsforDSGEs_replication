# 2026-11-20: S/D posterior with W from new paths at every evaluation (output_sd_pt_mc, SD_WMODE = mc) against the
# fixed-path posterior of the paper (output_sd_pt, SD_WMODE = crn): split R-hat, means of the Table 2 parameters and
# kappa, supply share (median and 90 percent interval), and the mean of log W_hat along the chains.
using DelimitedFiles, Statistics, Printf
P = joinpath(@__DIR__, "julia_hmc", "ELBNSPHMC")
load(d) = [readdlm(joinpath(P, d, "draws_seed$s.csv"), ',') for s in 1:4]
function rhat(c)
    s = vcat([[v[1:end÷2], v[end÷2+1:end]] for v in c]...); n = length(s[1])
    B = n * var(mean.(s)); W = mean(var.(s)); sqrt(((n - 1) / n * W + B / n) / W)
end
for d in ("output_sd_pt", "output_sd_pt_mc")
    R = load(d); h = String.(R[1][1, :]); X = [Float64.(r[2:end, :]) for r in R]; A = vcat(X...)
    col(n) = findfirst(==(n), h); r = [rhat([x[:, j] for x in X]) for j in 1:36]
    tp = A[:, col("cprobp")]; fp = A[:, col("cfc")]; kap = mean((1 .- 0.99 .* tp) .* (1 .- tp) ./ tp ./ ((fp .- 1) .* 10 .+ 1))
    sh = A[:, col("share")]
    @printf("[cmp] %-16s n=%d maxRhat %.3f (%s) share Rhat %.4f | thp %.3f thw %.3f kappa %.4f phi %.3f rpi %.3f rho %.3f sigc %.3f h %.3f | share %.3f [%.3f, %.3f] | logW mean %.3f sd %.3f\n",
            d, size(A, 1), maximum(r), h[argmax(r)], rhat([x[:, col("share")] for x in X]), mean(tp), mean(A[:, col("cprobw")]), kap, mean(fp),
            mean(A[:, col("crpi")]), mean(A[:, col("crr")]), mean(A[:, col("csigma")]), mean(A[:, col("chabb")]),
            median(sh), quantile(sh, 0.05), quantile(sh, 0.95), mean(A[:, col("logW")]), std(A[:, col("logW")]))
end
