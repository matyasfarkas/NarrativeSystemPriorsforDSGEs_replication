# targeted_w_chains_compare.jl (2026-11-22): short chains with the targeted W (SD_WMODE / AI_WMODE = reduced, N = 1,000,
# output_sd_pt_red, output_ai_gfc_red: 2,000 adaptive + 10,000 kept iterations, 4 chains) against the production chains
# (output_sd_pt, output_ai_gfc: W by 1,000 fixed full paths, 5,000 + 40,000). Reports, per narrative: the largest
# |difference of posterior means| in production posterior sd (and its parameter), the same for the share, split R-hat of
# the short chains (largest over parameters), and the in-chain check of W_hat against 1,000 new full paths.
# Output: targeted_w_chains_compare.csv.
using DelimitedFiles, Statistics, Printf
const PK = joinpath(@__DIR__, "julia_hmc", "ELBNSPHMC")
load(dir) = (A = [readdlm(joinpath(PK, dir, "draws_seed$s.csv"), ','; header = true) for s in 1:4]; (String.(vec(A[1][2])), [Float64.(a[1]) for a in A]))
function rhat(chs, j)                                           # split R-hat over the chains
    parts = Vector{Vector{Float64}}()
    for c in chs; n = div(size(c, 1), 2); push!(parts, c[1:n, j]); push!(parts, c[n+1:2n, j]); end
    n = length(parts[1]); m = length(parts); mu = mean.(parts); W = mean(var.(parts)); B = n * var(mu)
    sqrt(((n - 1) / n * W + B / n) / W)
end
out = ["narrative,n_short,n_prod,max_abs_dmean_sd,param,dmean_share_sd,share_mean_short,share_mean_prod,max_rhat_short,rhat_param,max_abs_z,z_param,frac_absz_gt2,wcheck_n,wcheck_mean,wcheck_sd,wcheck_absmax"]
for (nar, a, b, wfile, cw) in (("sd", "output_sd_pt_red", "output_sd_pt", "wcheck_seed", (2, 3)), ("aig", "output_ai_gfc_red", "output_ai_gfc", "wcheck_seed", (2, 3)))
    h, S = load(a); _, P = load(b); Sa = reduce(vcat, S); Pa = reduce(vcat, P)
    cols = vcat(1:36, findfirst(==("share"), h)); d = [(mean(Sa[:, j]) - mean(Pa[:, j])) / std(Pa[:, j]) for j in cols]
    k = argmax(abs.(d)); rh = [rhat(S, j) for j in cols]; kr = argmax(rh)
    # Monte Carlo error of each mean from the spread of the four chain means (both chain sets), in production posterior sd
    sem(chs, j) = std([mean(c[:, j]) for c in chs]) / sqrt(length(chs))
    z = [d[i] / sqrt(sem(S, cols[i])^2 + sem(P, cols[i])^2) * std(Pa[:, cols[i]]) for i in eachindex(cols)]; kz = argmax(abs.(z))
    wc = reduce(vcat, [Float64.(readdlm(joinpath(PK, a, "$(wfile)$s.csv"), ','; header = true)[1][:, [cw...]]) for s in 1:4])
    dw = wc[:, 1] .- wc[:, 2]
    push!(out, @sprintf("%s,%d,%d,%.4f,%s,%.4f,%.4f,%.4f,%.4f,%s,%.3f,%s,%.3f,%d,%.4f,%.4f,%.4f", nar, size(Sa, 1), size(Pa, 1), abs(d[k]), h[cols[k]],
          d[end], mean(Sa[:, end]), mean(Pa[:, end]), rh[kr], h[cols[kr]], abs(z[kz]), h[cols[kz]], mean(abs.(z) .> 2), length(dw), mean(dw), std(dw), maximum(abs.(dw))))
    println(out[end])
end
open(joinpath(@__DIR__, "targeted_w_chains_compare.csv"), "w") do io; foreach(r -> println(io, r), out); end
