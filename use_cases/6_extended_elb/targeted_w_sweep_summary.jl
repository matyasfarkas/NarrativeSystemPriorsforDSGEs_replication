# targeted_w_sweep_summary.jl (2026-11-22): summary of targeted_w_sweep_{sd,aig}.csv by theta set.
# err_red = reduced estimate (fixed draws) - reduced reference (N = 20,000 per block); z = (ref_red - ref_full) / se.
# Output: targeted_w_sweep_summary.csv.
using DelimitedFiles, Statistics, Printf
out = ["narrative,set,n,z_mean,z_sd,z_absmax,frac_absz_gt3,err1000_mean,err1000_sd,err1000_absmax,err4000_mean,err4000_sd,err4000_absmax,prod_minus_ref_mean,prod_minus_ref_sd,exact_max,cond_max,jit_absmax,nojit_absmax,logW_ref_min,logW_ref_max,t_red1000_med,t_red4000_med,t_full1000_med"]
for nar in ("sd", "aig")
    X, h = readdlm(joinpath(@__DIR__, "targeted_w_sweep_$(nar).csv"), ','; header = true); h = vec(String.(h))
    c(n) = findfirst(==(n), h); st = String.(X[:, c("set")]); num(n) = Float64.(X[:, c(n)])
    ok = String.(X[:, c("status")]) .== "ok"
    groups = [("own", startswith.(st, "own")), ("upd", st .== "upd"), ("prior", st .== "prior"), ("far", st .== "far"), ("all", trues(length(st)))]
    for (g, m) in groups
        m = m .& ok; n = sum(m); n == 0 && continue
        z = num("z")[m]; e1 = num("logW_red1000")[m] .- num("logW_ref_red")[m]; e4 = num("logW_red4000")[m] .- num("logW_ref_red")[m]
        pr = num("logW_prod")[m] .- num("logW_ref_red")[m]; pr = pr[isfinite.(pr)]
        jit = abs.(num("logW_red1000_jit1e10")[m] .- num("logW_red1000")[m]); nj = abs.(num("logW_red1000_nojit")[m] .- num("logW_red1000")[m])
        cond = max.(num("cond1")[m], num("cond2")[m]); rr = num("logW_ref_red")[m]
        f(v) = isempty(v) ? NaN : v
        push!(out, @sprintf("%s,%s,%d,%.3f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.2e,%.2e,%.2e,%.2e,%.3f,%.3f,%.4f,%.4f,%.4f",
              nar, g, n, mean(z), std(z), maximum(abs.(z)), mean(abs.(z) .> 3), mean(e1), std(e1), maximum(abs.(e1)), mean(e4), std(e4),
              maximum(abs.(e4)), isempty(pr) ? NaN : mean(pr), isempty(pr) ? NaN : std(pr), maximum(num("exact_maxdiff")[m]), maximum(cond),
              maximum(jit), (v = filter(isfinite, nj); isempty(v) ? NaN : maximum(v)), minimum(rr), maximum(rr), median(num("t_red1000")[m]),
              median(num("t_red4000")[m]), median(num("t_full1000")[m])))
        println(out[end])
    end
    @printf("%s: %d theta, %d failed\n", nar, length(ok), sum(.!ok))
end
open(joinpath(@__DIR__, "targeted_w_sweep_summary.csv"), "w") do io; foreach(r -> println(io, r), out); end
