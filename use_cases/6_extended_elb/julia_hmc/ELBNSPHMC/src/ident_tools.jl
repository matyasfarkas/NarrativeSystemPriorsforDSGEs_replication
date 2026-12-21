# ident_tools.jl (2026-12-14)
# Tools for the identification diagnostics (plan we-received-the-following-eager-hopcroft), generic in the number type so
# that ForwardDiff can differentiate them.
#
# sr12: the sacrifice ratio over 12 quarters at theta, as in
# 7_consolidated_applications/scripts/sacrifice_ratio_v3.m: SR12 = [sum_{h<=12} -y_h / 4] / [sum_{h<=12} -pinfobs_h] for the
# response to a monetary-policy shock. The ratio does not depend on the size of the shock, so no normalization is needed.

"SR12 at theta (36 estimated parameters in the order of the Julia chains)."
function sr12(theta::AbstractVector, model, data::KeyedArray, config::ELBConfig; H::Integer = 12)
    par = _select_combine(config)(theta)
    A, B, C, dd, obs, sv, sh, opts, si_ = _solution_matrices_missing(model, par, data, config)
    iy = findfirst(==(:y), sv); ip = findfirst(==(:pinfobs), sv); em = findfirst(==(:em), sh)
    (iy === nothing || ip === nothing || em === nothing) && error("y, pinfobs or em not in the state space")
    x = B[:, em]; sy = zero(eltype(x)); sp = zero(eltype(x))
    for h in 1:H
        sy += x[iy]; sp += x[ip]
        h < H && (x = A * x)
    end
    return (sy / 4) / sp
end

"Kimball slope of the Phillips curve from theta_p and the gross markup (beta = 0.99, curvature 10)."
kappa_kimball(tp, fp) = (1 - 0.99 * tp) * (1 - tp) / tp / ((fp - 1) * 10 + 1)

"""Log density of the impulse-response prior of Section 4 (target and bands of Canova et al., hf_irfs.mat), as
1_irf_matching/step2.../Smets_Wouters_2007_45_irf_s66t_prior_restrictions.m: responses of y, pinfobs and robs to a
monetary-policy shock normalized to a 25 bp funds-rate impact; at each horizon a normal density with standard deviation
max(target sd / 3, 0.02)."""
function irf_canova_logk(theta::AbstractVector, model, data::KeyedArray, config::ELBConfig, tmean::AbstractMatrix, tstd::AbstractMatrix;
                         tightness = 3, floor = 0.02)
    par = _select_combine(config)(theta)
    A, B, C, dd, obs, sv, sh, opts, si_ = _solution_matrices_missing(model, par, data, config)
    io = [findfirst(==(s), sv) for s in (:y, :pinfobs, :robs)]; em = findfirst(==(:em), sh)
    any(isnothing, io) && error("y, pinfobs or robs not in the state space")
    H = size(tmean, 2); x = B[:, em]; irf = zeros(eltype(x), 3, H)
    for h in 1:H
        irf[:, h] = x[io]
        h < H && (x = A * x)
    end
    irf = irf .* (0.25 / irf[3, 1])
    lp = zero(eltype(x))
    for v in 1:3, h in 1:H
        s = max(tstd[v, h] / tightness, floor)
        lp += -log(s) - 0.5 * log(2pi) - 0.5 * ((irf[v, h] - tmean[v, h]) / s)^2
    end
    return lp
end
