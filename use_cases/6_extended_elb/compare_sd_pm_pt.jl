# 2026-11-17: compare the S/D narrative posterior normalized once (output_sd_pm) with the posterior normalized at each draw
# (output_sd_pt, W by Monte Carlo over 1,000 fixed shock paths). Per parameter: means, 90% intervals, the difference in units
# of the old posterior sd; plus the Kimball slope, the share and log W. Writes compare_sd_pm_pt.csv.
using DelimitedFiles, Statistics, Printf
const B = joinpath(@__DIR__, "julia_hmc", "ELBNSPHMC")
function load(d)
    fs = filter(f -> startswith(f, "draws_seed"), readdir(joinpath(B, d)))
    R = [readdlm(joinpath(B, d, f), ',') for f in fs]
    return String.(R[1][1, :]), vcat([Float64.(r[2:end, :]) for r in R]...), length(fs)
end
ho, Do, no = load("output_sd_pm"); hn, Dn, nn = load(get(ENV, "SD_NEWDIR", "output_sd_pt"))
col(h, D, n) = D[:, findfirst(==(n), h)]
q(v, p) = quantile(v, p)
kap(h, D) = (tp = col(h, D, "cprobp"); fp = col(h, D, "cfc"); (1 .- 0.99 .* tp) .* (1 .- tp) ./ tp ./ ((fp .- 1) .* 10 .+ 1))
rows = Any[]
@printf("%-11s %9s %17s %9s %17s %7s\n", "param", "old mean", "old 90%", "new mean", "new 90%", "d/sd")
for n in vcat(ho[1:36], ["kappa", "share"])
    a = n == "kappa" ? kap(ho, Do) : col(ho, Do, n); b = n == "kappa" ? kap(hn, Dn) : col(hn, Dn, n)
    z = (mean(b) - mean(a)) / std(a)
    push!(rows, (n, mean(a), q(a, .05), q(a, .95), mean(b), q(b, .05), q(b, .95), z))
    @printf("%-11s %9.4f [%7.4f,%7.4f] %9.4f [%7.4f,%7.4f] %7.2f\n", n, mean(a), q(a, .05), q(a, .95), mean(b), q(b, .05), q(b, .95), z)
end
lw = col(hn, Dn, "logW")
@printf("\nnew logW: mean %.3f sd %.3f [%.3f, %.3f]; draws old %d (%d chains), new %d (%d chains)\n", mean(lw), std(lw), q(lw, .05), q(lw, .95), size(Do, 1), no, size(Dn, 1), nn)
zs = [r[8] for r in rows[1:36]]
@printf("max |d/sd| over 36 params: %.2f (%s); number with |d/sd| > 0.5: %d\n", maximum(abs.(zs)), rows[argmax(abs.(zs))][1], count(abs.(zs) .> 0.5))
open(joinpath(@__DIR__, "compare_sd_pm_pt.csv"), "w") do io
    println(io, "param,old_mean,old_p05,old_p95,new_mean,new_p05,new_p95,diff_in_old_sd")
    for r in rows; println(io, join(r, ",")); end
end
