# 2026-11-17: the Julia ELB package uses a different prior from the Dynare runs: its shock standard deviations follow
# MacroModelling.InverseGamma(0.1, 2, mu-sigma) instead of Dynare's inv_gamma (type 1), and every prior is truncated to
# the parameter bounds and renormalized (Dynare runs use prior_trunc = 0). The likelihoods agree exactly. To put the
# log MDD of the Julia columns on the Dynare prior: with d = log pi_J - log pi_D,
#   Julia-sampled posterior (elb, ei, sd):  log m_D = log m_J + log E_{post_J}[exp(-d)]
#   Updated (Dynare draws, Julia kernel):   log m_D = log m_J - log E_{post_D}[exp(d)]
# This script writes the thinned draws (the same 2,000 rows as compute_mdd.jl) with log pi_J, in Dynare parameter names;
# mdd_prior_switch.m adds log pi_D and the two expectations. Output: mdd_prior_switch_<col>.csv.
using ELBNSPHMC, DelimitedFiles, Distributions
const E = ELBNSPHMC
const U = normpath(joinpath(@__DIR__, ".."))
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
const B = E.PACKAGE_ROOT
pri = default_estimated_prior_distributions()
lpJ(th) = sum(logpdf(pri[k], th[k]) for k in eachindex(th))
load_julia(dir) = vcat([Float64.(readdlm(joinpath(B, dir, f), ',', skipstart = 1)[:, 1:36]) for f in filter(f -> startswith(f, "draws_seed"), readdir(joinpath(B, dir)))]...)
function load_dynare(f)
    R = readdlm(f, ','); h = String.(R[1, :])
    Float64.(R[2:end, [findfirst(==(replace(n, r"^z_" => "")), h) for n in jn]])
end
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final", "p6_2026-10-30", "stageC")
for (col, X) in (("upd", load_dynare(joinpath(S, "draws_upd66_10k.csv"))), ("elb", load_julia("output_elb_full_ext")),
                 ("ei", load_julia("output_ei_full")), ("sd", load_julia("output_sd_pt")))
    idx = round.(Int, range(1, size(X, 1); length = min(2000, size(X, 1))))
    open(joinpath(@__DIR__, "mdd_prior_switch_$(col).csv"), "w") do io
        println(io, join(vcat(replace.(jn, r"^z_" => ""), ["lpJ"]), ","))
        for i in idx; println(io, join(vcat(X[i, :], lpJ(X[i, :])), ",")); end
    end
    println("[export] $col: $(length(idx)) draws")
end
