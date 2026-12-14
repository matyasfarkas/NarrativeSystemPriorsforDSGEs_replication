# 2026-11-12: convergence of the 1966-2025 ELB and E+I chains (run_elb_full_rwmh.jl): split R-hat and ESS of the
# parameters, ll and lp (MCMCChains, 4 chains), and the number of expansionary lower-bound quarters (posterior median).
using MCMCChains, DelimitedFiles, Statistics, Printf
B = joinpath(@__DIR__, "julia_hmc", "ELBNSPHMC")
for spec in split(get(ENV, "ES_SPECS", "elb,ei"), ",")
    dir = joinpath(B, "output_$(spec)_full" * get(ENV, "ES_TAG_" * uppercase(spec), "")); fs = filter(f -> startswith(f, "draws_seed"), readdir(dir))
    Ds = [readdlm(joinpath(dir, f), ','; header = true) for f in fs]; hdr = String.(vec(Ds[1][2]))
    X = [Float64.(d[1]) for d in Ds]; n = minimum(size.(X, 1))
    ch = Chains(cat([x[1:n, :] for x in X]...; dims = 3), Symbol.(hdr)); er = ess_rhat(ch)
    rh = er[:, :rhat]; es = er[:, :ess]; p = 1:36
    @printf("%s: %d chains x %d; max R-hat params %.4f (%s), min ESS %.0f; R-hat ll %.4f lp %.4f\n", spec, length(X), n,
            maximum(rh[p]), hdr[argmax(rh[p])], minimum(es[p]), rh[findfirst(==("ll"), hdr)], rh[findfirst(==("lp"), hdr)])
    P = reduce(vcat, [x[1:n, :] for x in X]); k = findfirst(==("nexp"), hdr)
    @printf("   median nexp %.1f; mean ll %.2f; chain means of ll: %s\n", median(P[:, k]), mean(P[:, findfirst(==("ll"), hdr)]),
            join([@sprintf("%.1f", mean(x[1:n, findfirst(==("ll"), hdr)])) for x in X], " "))
end
