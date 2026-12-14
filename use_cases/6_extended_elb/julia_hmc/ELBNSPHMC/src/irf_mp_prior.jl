# Optional differentiable system prior on the MP-shock IRF of a single observable.
# Propagates config.irf_shock through the smoother's first-order solution (A, B),
# normalizes to config.irf_robs_target on the robs impact, and applies a Gaussian
# penalty toward config.irf_target over horizons 1:length(irf_target). Used to
# require a LARGER inflation response (steeper Phillips curve) while keeping the
# em>=0 ELB kernel. Returns 0 when config.irf_prior is false, so the default
# posterior is unchanged. Mirrors compute_mp_irfs in the IRF-matching package.
function mp_irf_logprior(smooth::SmoothResult, config::ELBConfig)
    config.irf_prior || return zero(eltype(smooth.B))
    H = length(config.irf_target)
    T = eltype(smooth.B)
    H == 0 && return zero(T)
    shk = findfirst(==(config.irf_shock), smooth.shocks_axis)
    oi  = findfirst(==(config.irf_obs), smooth.state_variables)
    ri  = findfirst(==(:robs), smooth.state_variables)
    (shk === nothing || oi === nothing || ri === nothing) && return zero(T)

    xh = copy(smooth.B[:, shk])                 # impact response over states+obs
    obs_irf = Vector{T}(undef, H); robs_irf = Vector{T}(undef, H)
    obs_irf[1] = xh[oi]; robs_irf[1] = xh[ri]
    @inbounds for h in 2:H
        xh = smooth.A * xh
        obs_irf[h] = xh[oi]; robs_irf[h] = xh[ri]
    end
    abs(robs_irf[1]) < T(1e-10) && return zero(T)   # degenerate policy impact
    scale = T(config.irf_robs_target) / robs_irf[1]

    lp = zero(T)
    @inbounds for h in 1:H
        d = (obs_irf[h] * scale - T(config.irf_target[h])) / T(config.irf_sd)
        lp += -T(0.5) * d * d
    end
    return lp
end
