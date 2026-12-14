# ELB system prior on the smoothed monetary-policy shocks.
#
# Four kernel variants are supported. The first two restrict the contemporaneous
# shock em at the ELB quarters; the second two ("flipped" identification) drop
# that restriction and instead constrain the six anticipated MP shocks em_l1
# through em_l6 by historical FG narrative.
#
#   :onesided  (default)  — soft sign restriction em ≥ 0 at ELB quarters:
#       penalty_t(θ) = log Φ( em_smoothed_t(θ) / σ_elb )
#     em_t ≥ +σ_elb → penalty ≈ 0
#     em_t = 0      → penalty = log(0.5) ≈ -0.69
#     em_t < 0      → penalty grows like -0.5 (em_t/σ_elb)² (sharp)
#
#   :zero_centered        — tight two-sided penalty toward zero on em at ELB
#                           quarters:
#       penalty_t(θ) = -0.5 (em_smoothed_t(θ) / σ_zero)²
#
#   :fg_zero_outside (V1) — em_l_k ≈ 0 outside FG-active quarters; the
#       contemporaneous em is unrestricted:
#       penalty_{t,k}(θ) = -0.5 (em_l_k_t(θ) / σ_outside)²,
#       summed over k = 1..6 and t ∉ fg_active_indices.
#
#   :fg_expansionary_at_active (V2) — V1 plus an expansionary sign restriction
#       on em_l_k inside FG-active quarters (announced policy = anticipated
#       rate cut = em_l_k ≤ 0 under SW07 sign convention):
#       penalty_{t,k}(θ) = -0.5 (em_l_k_t / σ_outside)²  for t ∉ FG-active,
#       penalty_{t,k}(θ) = log Φ(-em_l_k_t / σ_inside)   for t ∈ FG-active,
#       summed over k = 1..6.
#
# All kernels are differentiable everywhere and compatible with ForwardDiff.
# Log-normalizing constants on Gaussian penalties are dropped (parameter-
# independent).

function _shock_index(result::SmoothResult, shock::Symbol)
    idx = findfirst(==(shock), result.shocks_axis)
    idx === nothing && error("Shock $(shock) not in smoother shock axis $(result.shocks_axis).")
    return idx
end

# Position of a state variable in the smoother's state axis (used by the
# smoother-equivalence diagnostic in diagnostics.jl).
function _state_index(result::SmoothResult, variable::Symbol)
    idx = findfirst(==(variable), result.state_variables)
    idx === nothing && error("Variable $(variable) not in smoother state axis.")
    return idx
end

const _FG_ANTICIPATED_SHOCKS = (:em_l1, :em_l2, :em_l3, :em_l4, :em_l5, :em_l6)

"""
    elb_nsp_logprior(smooth::SmoothResult, config::ELBConfig = ELBConfig()) -> Real

Dispatch on `config.kernel`:
- `:onesided`                  → sum of `logcdf(Normal(), em_t / elb_scale)`
                                 over `elb_indices`, applied to `:em`.
- `:zero_centered`             → sum of `-0.5 (em_t / elb_scale_zero)^2`
                                 over `elb_indices`, applied to `:em`.
- `:fg_zero_outside`           → sum of `-0.5 (em_l_k_t / fg_outside_scale)^2`
                                 over t ∉ `fg_active_indices` and k = 1..6.
- `:fg_expansionary_at_active` → the V1 penalty plus
                                 `logcdf(Normal(), -em_l_k_t / fg_inside_scale)`
                                 over t ∈ `fg_active_indices` and k = 1..6.

All kernels are type-generic over the smoothed-shock element type, so
ForwardDiff's `Dual` numbers propagate naturally.
"""
function elb_nsp_logprior(smooth::SmoothResult, config::ELBConfig = ELBConfig())
    T = size(smooth.smoothed_shocks, 2)
    lp = zero(eltype(smooth.smoothed_shocks))
    if config.kernel === :onesided
        em_idx = _shock_index(smooth, :em)
        σ = config.elb_scale
        std_normal = Distributions.Normal()
        @inbounds for t in config.elb_indices
            @assert 1 <= t <= T "ELB index $(t) out of range 1:$(T)."
            em_t = smooth.smoothed_shocks[em_idx, t]
            lp += logcdf(std_normal, em_t / σ)
        end
    elseif config.kernel === :zero_centered
        em_idx = _shock_index(smooth, :em)
        σ = config.elb_scale_zero
        @inbounds for t in config.elb_indices
            @assert 1 <= t <= T "ELB index $(t) out of range 1:$(T)."
            em_t = smooth.smoothed_shocks[em_idx, t]
            lp += -0.5 * (em_t / σ)^2
        end
    elseif config.kernel === :fg_zero_outside
        σ_out = config.fg_outside_scale
        active = Set(config.fg_active_indices)
        for shock in _FG_ANTICIPATED_SHOCKS
            k_idx = _shock_index(smooth, shock)
            @inbounds for t in 1:T
                t in active && continue
                em_t = smooth.smoothed_shocks[k_idx, t]
                lp += -0.5 * (em_t / σ_out)^2
            end
        end
    elseif config.kernel === :fg_expansionary_at_active
        σ_out = config.fg_outside_scale
        σ_in  = config.fg_inside_scale
        active = Set(config.fg_active_indices)
        std_normal = Distributions.Normal()
        for shock in _FG_ANTICIPATED_SHOCKS
            k_idx = _shock_index(smooth, shock)
            @inbounds for t in 1:T
                em_t = smooth.smoothed_shocks[k_idx, t]
                if t in active
                    @assert 1 <= t <= T "FG-active index $(t) out of range 1:$(T)."
                    lp += logcdf(std_normal, -em_t / σ_in)
                else
                    lp += -0.5 * (em_t / σ_out)^2
                end
            end
        end
    else
        error("Unknown ELB kernel $(config.kernel); expected :onesided, :zero_centered, :fg_zero_outside, or :fg_expansionary_at_active.")
    end
    return lp
end
