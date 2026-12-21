# 2026-12-14: parity of the Julia IRF-prior log density (src/ident_tools.jl, irf_canova_logk) with the Dynare logK of
# 1_irf_matching/twomode/twomode66_points.csv at the ten starts and modes.
using ELBNSPHMC, MAT, AxisKeys, Statistics, Printf, DelimitedFiles
const E = ELBNSPHMC
Base.include(E, joinpath(E.PACKAGE_ROOT, "src", "ident_tools.jl"))
const U = normpath(joinpath(@__DIR__, "..")); const T2 = joinpath(U, "1_irf_matching", "twomode")
raw = matread(joinpath(U, "3_narrative_restrictions", "post_pandemic", "postcovid_supplydemand", "sd66", "usmodel_data_extended_covidmissing.mat"))
src = [:dy, :dc, :dinve, :labobs, :pinfobs, :dw, :robs]; dst = [:dy, :dc, :dinve, :labobs, :pinfobs, :dwobs, :robs]
D = KeyedArray(reduce(vcat, [reshape(vec(Float64.(raw[string(s)]))[75:314], 1, :) for s in src]); Variable = dst, Time = 1:240)
cfg = ELBConfig(presample_periods = 4); model = load_sw07_model()
jn = String.(readdlm(joinpath(E.PACKAGE_ROOT, "output_elb2019_onesided_full_s66", "posterior_parameter_means.csv"), ',', skipstart = 1)[:, 1])
tg = matread(joinpath(U, "1_irf_matching", "output", "hf_irfs.mat")); H = Int(tg["H"])
tm = tg["irf_var_mean"][:, 1:H]; ts = tg["irf_var_std"][:, 1:H]
pts = readdlm(joinpath(T2, "twomode66_points.csv"), ',', skipstart = 1)
files = Dict("upd66_mode" => "upd66_mode.mat", "publ_mode_orig" => "base_from_FT_orig_point_mode.mat",
             "second_mode_orig" => "base_from_FT_alt_point_mode.mat", "irf66_mean" => "irf66_mean_start.mat", "ei66_mean" => "ei66_mean_start.mat")
theta_of(f) = (m = matread(joinpath(T2, f)); nm = vec(String.(m["parameter_names"])); x = vec(m["xparam1"]);
               [x[findfirst(==(replace(n, r"^z_" => "")), nm)] for n in jn])
md = 0.0
for i in 1:size(pts, 1)
    lab = String(pts[i, 1])
    f = startswith(lab, "start_") ? files[replace(lab, "start_" => "")] : "m66_from_" * replace(lab, "mode_from_" => "") * ".mat"
    lk = E.irf_canova_logk(theta_of(f), model, D, cfg, tm, ts); global md = max(md, abs(lk - pts[i, 4]))
    @printf("[irfk] %-28s Julia %10.4f Dynare %10.4f\n", lab, lk, pts[i, 4])
end
@printf("[irfk] max |Julia - Dynare| %.2e (H = %d)\n", md, H)
