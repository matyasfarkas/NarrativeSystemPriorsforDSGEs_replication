# Monetary-policy shock IRFs for the 2019Q4 ELB sign-restriction full runs:
# onesided (em>=0) vs zero_centered (em~=0), with the baseline extended mode as
# a no-restriction reference. Visualizes the asymmetry finding (r_pi 1.70 vs 1.02
# => different transmission). Each IRF normalized to a 25bp quarterly (=100bp
# annualized) FFR impact, so the shock-size convention cancels.
#
# Saves elb2019_mpirf.mat: H, base_{robs,y,pinf}, and for each spec
# {robs,y,pinf}_{p05,p50,p95}.

using ELBNSPHMC, MacroModelling, MAT, CSV, DataFrames, Statistics, Printf

const MODEL = load_sw07_model()              # Smets_Wouters_2007_linear
const H = 20
const BURN = 150                             # full runs: 150 warmup draws in the CSV
const OPTS = MacroModelling.merge_calculation_options(verbose = false)

function mp_irf(params)
    try
        MacroModelling.solve!(MODEL, opts = OPTS, algorithm = :first_order, parameters = params)
        irf = get_irf(MODEL, shocks = [:em], periods = H)
        vn = axiskeys(irf, 1)
        gv(v) = collect(irf[findfirst(==(v), vn), :, 1])
        robs = gv(:robs); y = gv(:y); pinf = gv(:pinfobs)
        abs(robs[1]) < 1e-6 && return nothing
        s = 0.25 / robs[1]
        return (robs = robs .* s, y = y .* s, pinf = pinf .* s)
    catch err
        @warn "IRF solve failed" err
        return nothing
    end
end

pct(M, q) = [quantile(M[:, h], q) for h in 1:size(M, 2)]
stack(V) = reduce(vcat, (v' for v in V))

function spec_bands(subdir)
    dir = joinpath(@__DIR__, "julia_hmc", "ELBNSPHMC", subdir)
    df = CSV.read(joinpath(dir, "hmc_chains.csv"), DataFrame)
    rows = (BURN+1):nrow(df)
    R = Vector{Vector{Float64}}(); Y = similar(R); P = similar(R)
    for i in rows
        theta = [df[i, Symbol("theta_estimated[$j]")] for j in 1:36]
        r = mp_irf(ELBNSPHMC.combine_parameters(theta))
        r === nothing && continue
        push!(R, r.robs); push!(Y, r.y); push!(P, r.pinf)
    end
    Rm = stack(R); Ym = stack(Y); Pm = stack(P)
    @printf("  %-28s %d draws  robs[1..4]=%s  y trough=%.3f\n", subdir, length(R),
            string(round.(pct(Rm,0.50)[1:4], digits=3)), minimum(pct(Ym,0.50)))
    return Dict(
        "robs_p05"=>pct(Rm,0.05), "robs_p50"=>pct(Rm,0.50), "robs_p95"=>pct(Rm,0.95),
        "y_p05"=>pct(Ym,0.05),    "y_p50"=>pct(Ym,0.50),    "y_p95"=>pct(Ym,0.95),
        "pinf_p05"=>pct(Pm,0.05), "pinf_p50"=>pct(Pm,0.50), "pinf_p95"=>pct(Pm,0.95),
        "ndraw"=>length(R))
end

# baseline extended mode (no restriction, full-sample mode) as reference
xmode = vec(matread(normpath(joinpath(@__DIR__, "sw07_baseline_extended",
              "Output", "sw07_baseline_extended_mode.mat")))["xparam1"])
irf0 = mp_irf(ELBNSPHMC.combine_parameters(xmode))
irf0 === nothing && error("baseline IRF failed")
@printf("baseline mode: robs[1..4]=%s  y trough=%.3f\n",
        string(round.(irf0.robs[1:4], digits=3)), minimum(irf0.y))

one = spec_bands("output_elb2019_onesided_full")
zero = spec_bands("output_elb2019_zero_centered_full")

out = Dict("H"=>H, "base_robs"=>irf0.robs, "base_y"=>irf0.y, "base_pinf"=>irf0.pinf)
for (pfx, d) in (("one_", one), ("zero_", zero))
    for (k, v) in d; out[pfx*k] = v; end
end
matwrite(joinpath(@__DIR__, "elb2019_mpirf.mat"), out)
println("Saved elb2019_mpirf.mat")
