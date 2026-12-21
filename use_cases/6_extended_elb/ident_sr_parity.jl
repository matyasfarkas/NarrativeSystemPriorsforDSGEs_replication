# 2026-12-14: parity of the Julia SR12 (src/ident_tools.jl) with the Dynare SR12 of ll_sr_scatter.m (output/sw/ll_sr_draws.csv)
# at 10 Updated draws and 5 E+I draws, and a ForwardDiff gradient of SR12 checked against central differences.
using ELBNSPHMC, MAT, AxisKeys, Statistics, Printf, DelimitedFiles, ForwardDiff
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ident_tools.jl"))
const U = normpath(joinpath(@__DIR__, ".."))
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
S = joinpath(U, "7_consolidated_applications", "fit_eval", "s66final")
L = readdlm(joinpath(U, "7_consolidated_applications", "output", "sw", "ll_sr_draws.csv"), ',', skipstart = 1)
maxd = 0.0
for (col, file, rws) in (("Updated", "draws_upd66_10k.csv", 1:10), ("E+I", "draws_ei66_full.csv", 1:5))
    R = readdlm(joinpath(S, file), ','); h = String.(R[1, :])
    sel = findall(i -> L[i, 1] == col, 1:size(L, 1))[rws]
    for i in sel
        row = Int(L[i, 2]); th = Float64.([R[row + 1, findfirst(==(replace(n, r"^z_" => "")), h)] for n in jn])
        s = E.sr12(th, model, D, cfg); global maxd = max(maxd, abs(s - L[i, 4]))
        @printf("[srpar] %-7s row %5d Julia %.6f Dynare %.6f\n", col, row, s, L[i, 4])
    end
end
@printf("[srpar] max |Julia - Dynare| %.2e\n", maxd)
R = readdlm(joinpath(S, "draws_upd66_10k.csv"), ','); h = String.(R[1, :])
th = Float64.([R[2, findfirst(==(replace(n, r"^z_" => "")), h)] for n in jn])
g = ForwardDiff.gradient(t -> E.sr12(t, model, D, cfg), th)
fd = [(E.sr12(th .+ 1e-6 .* (1:36 .== k), model, D, cfg) - E.sr12(th .- 1e-6 .* (1:36 .== k), model, D, cfg)) / 2e-6 for k in 1:36]
@printf("[srpar] gradient: max |AD - FD| %.2e (max |AD| %.2e)\n", maximum(abs.(g .- fd)), maximum(abs.(g)))
println("==SR PARITY DONE==")
