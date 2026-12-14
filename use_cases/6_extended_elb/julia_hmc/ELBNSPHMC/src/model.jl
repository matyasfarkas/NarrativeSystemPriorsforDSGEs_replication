# Model handles and the estimated/fixed parameter machinery. combine_parameters
# packs the estimated vector (in estimation order) plus the 5 fixed values into
# the full ordering MacroModelling expects; the *_fg variants append the 6
# anticipated-shock sds (z_em_l1..z_em_l6) at the end for backward compatibility.

load_sw07_model() = Smets_Wouters_2007_linear

# FG-augmented model loader (m1010-style anticipated MP shock structure with
# 6 horizons + 6 OIS-style forward-rate observables).
load_sw07_fg_model() = Smets_Wouters_2007_linear_fg

# Parameter machinery for the FG variant. We add 6 anticipated-shock standard
# deviations (z_em_l1..z_em_l6) at the END of the estimated vector to keep the
# layout backward-compatible.
estimated_parameter_names_fg() = vcat(estimated_parameter_names(), [:z_em_l1, :z_em_l2, :z_em_l3, :z_em_l4, :z_em_l5, :z_em_l6])

full_parameter_names_fg() = vcat(full_parameter_names(), [:z_em_l1, :z_em_l2, :z_em_l3, :z_em_l4, :z_em_l5, :z_em_l6])

default_estimated_start_fg() = vcat(default_estimated_start(), fill(0.05, 6))

function default_estimated_prior_distributions_fg()
    base = default_estimated_prior_distributions()
    # Use the same diffuse InverseGamma prior as for z_em.
    anticipated = [MacroModelling.InverseGamma(0.1, 2.0, 0.001, 3.0, μσ = true) for _ in 1:6]
    return vcat(base, anticipated)
end

function combine_parameters_fg(estimated::AbstractVector, fixed::AbstractVector = fixed_parameter_values())
    n_base = length(estimated_parameter_names())
    @assert length(estimated) == n_base + 6 "FG combine_parameters expects $(n_base + 6) estimated parameters; got $(length(estimated))."
    base_vec = combine_parameters(estimated[1:n_base], fixed)
    return vcat(base_vec, estimated[(n_base + 1):end])
end

fixed_parameter_names() = [:ctou, :clandaw, :cg, :curvp, :curvw]

estimated_parameter_names() = [
    :z_ea, :z_eb, :z_eg, :z_eqs, :z_em, :z_epinf, :z_ew,
    :crhoa, :crhob, :crhog, :crhoqs, :crhoms, :crhopinf, :crhow,
    :cmap, :cmaw, :csadjcost, :csigma, :chabb, :cprobw, :csigl,
    :cprobp, :cindw, :cindp, :czcap, :cfc, :crpi, :crr, :cry,
    :crdy, :constepinf, :constebeta, :constelab, :ctrend, :cgy, :calfa
]

full_parameter_names() = [
    :ctou, :clandaw, :cg, :curvp, :curvw, :calfa, :csigma, :cfc, :cgy,
    :csadjcost, :chabb, :cprobw, :csigl, :cprobp, :cindw, :cindp,
    :czcap, :crpi, :crr, :cry, :crdy, :crhoa, :crhob, :crhog, :crhoqs,
    :crhoms, :crhopinf, :crhow, :cmap, :cmaw, :constelab, :constepinf,
    :constebeta, :ctrend, :z_ea, :z_eb, :z_eg, :z_em, :z_ew, :z_eqs,
    :z_epinf
]

fixed_parameter_values() = [0.025, 1.5, 0.18, 10.0, 10.0]

function default_estimated_start()
    return [
        0.4618, 1.8513, 0.6090, 0.6017, 0.2397, 0.1455, 0.2089,
        0.9977, 0.5799, 0.9957, 0.7165, 0.01, 0.01, 0.01,
        0.01, 0.01, 6.0144, 1.5, 0.6361, 0.8087, 1.9423,
        0.6, 0.3243, 0.47, 0.2696, 1.5, 1.488, 0.8762,
        0.0593, 0.2347, 0.7, 0.7420, 0.0, 0.3982, 0.51, 0.24
    ]
end

function default_estimated_prior_distributions()
    return [
        MacroModelling.InverseGamma(0.1, 2.0, 0.01, 3.0, μσ = true),
        MacroModelling.InverseGamma(0.1, 2.0, 0.025, 5.0, μσ = true),
        MacroModelling.InverseGamma(0.1, 2.0, 0.01, 3.0, μσ = true),
        MacroModelling.InverseGamma(0.1, 2.0, 0.01, 3.0, μσ = true),
        MacroModelling.InverseGamma(0.1, 2.0, 0.01, 3.0, μσ = true),
        MacroModelling.InverseGamma(0.1, 2.0, 0.01, 3.0, μσ = true),
        MacroModelling.InverseGamma(0.1, 2.0, 0.01, 3.0, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.001, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Beta(0.5, 0.2, 0.01, 0.9999, μσ = true),
        MacroModelling.Normal(4.0, 1.5, 2.0, 15.0),
        MacroModelling.Normal(1.50, 0.375, 0.25, 3.0),
        MacroModelling.Beta(0.7, 0.1, 0.001, 0.99, μσ = true),
        MacroModelling.Beta(0.5, 0.1, 0.3, 0.95, μσ = true),
        MacroModelling.Normal(2.0, 0.75, 0.25, 10.0),
        MacroModelling.Beta(0.5, 0.10, 0.5, 0.95, μσ = true),
        MacroModelling.Beta(0.5, 0.15, 0.01, 0.99, μσ = true),
        MacroModelling.Beta(0.5, 0.15, 0.01, 0.99, μσ = true),
        MacroModelling.Beta(0.5, 0.15, 0.01, 0.99999, μσ = true),
        MacroModelling.Normal(1.25, 0.125, 1.0, 3.0),
        MacroModelling.Normal(1.5, 0.25, 1.0, 3.0),
        MacroModelling.Beta(0.75, 0.10, 0.5, 0.975, μσ = true),
        MacroModelling.Normal(0.125, 0.05, 0.001, 0.5),
        MacroModelling.Normal(0.125, 0.05, 0.001, 0.5),
        MacroModelling.Gamma(0.625, 0.1, 0.1, 2.0, μσ = true),
        MacroModelling.Gamma(0.25, 0.1, 0.01, 2.0, μσ = true),
        MacroModelling.Normal(0.0, 2.0, -10.0, 10.0),
        MacroModelling.Normal(0.4, 0.10, 0.1, 0.8),
        MacroModelling.Normal(0.5, 0.25, 0.01, 2.0),
        MacroModelling.Normal(0.3, 0.05, 0.01, 1.0)
    ]
end

function combine_parameters(estimated::AbstractVector, fixed::AbstractVector = fixed_parameter_values())
    @assert length(estimated) == length(estimated_parameter_names())
    @assert length(fixed) == length(fixed_parameter_names())

    z_ea, z_eb, z_eg, z_eqs, z_em, z_epinf, z_ew,
    crhoa, crhob, crhog, crhoqs, crhoms, crhopinf, crhow,
    cmap, cmaw, csadjcost, csigma, chabb, cprobw, csigl,
    cprobp, cindw, cindp, czcap, cfc, crpi, crr, cry,
    crdy, constepinf, constebeta, constelab, ctrend, cgy, calfa = estimated

    ctou, clandaw, cg, curvp, curvw = fixed

    return [
        ctou, clandaw, cg, curvp, curvw, calfa, csigma, cfc, cgy,
        csadjcost, chabb, cprobw, csigl, cprobp, cindw, cindp,
        czcap, crpi, crr, cry, crdy, crhoa, crhob, crhog, crhoqs,
        crhoms, crhopinf, crhow, cmap, cmaw, constelab, constepinf,
        constebeta, ctrend, z_ea, z_eb, z_eg, z_em, z_ew, z_eqs,
        z_epinf
    ]
end
