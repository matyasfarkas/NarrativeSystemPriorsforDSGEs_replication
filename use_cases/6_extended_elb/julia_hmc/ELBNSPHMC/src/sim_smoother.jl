# sim_smoother.jl (2026-11-09)
# Exact pseudo-marginal evaluation of a shock-dependent system prior.
#
# The system-prior term of the paper is S(theta; y, s) = E[ K(s | Psi(theta, eps)) | y, theta ], the kernel averaged
# over the distribution of the shocks given the data. This file draws shock paths from that distribution with the
# simulation smoother of Durbin and Koopman (2002) and averages the kernel over the draws. The average is a positive,
# unbiased estimator of S, so a Metropolis-Hastings chain that keeps the estimate at the current point targets the
# exact posterior (Andrieu and Roberts 2009).
#
# State space (as in smoother_missing.jl): x_t = A x_{t-1} + B eps_t, eps_t ~ N(0, I); y_t = C x_t, with NaN = missing;
# x_1 ~ N(0, P0) (the filter starts from a_{1|0} = 0, P_{1|0} = P0).
#
# Durbin-Koopman (2002): draw (x+, eps+) from the model, form y+ = C x+ with the same missing pattern as y, and set
#     eps~ = eps+ + E[eps | y] - E[eps | y+] = eps+ + E[eps | y - y+],
# which is a draw from p(eps | y). E[eps | .] is linear in the data and the filter gains do not depend on the data, so
# the filter is run once and each draw needs one forward pass for the innovations and one backward pass.
# Var(eps_t | y) = I - B' N_{t-1} B is computed analytically for the diagnostics.

using LinearAlgebra: cholesky, Symmetric, I, diag
using Random: AbstractRNG, randn

struct GainStore{T}
    masks::Vector{BitVector}
    K::Vector{Matrix{T}}        # filter gain P_{t|t-1} C_t' F_t^{-1} (n_state x n_obs_t)
    iF::Vector{Matrix{T}}
    L::Vector{Matrix{T}}        # transition residual A - A K_t C_t (as in smoother_missing.jl)
    shock_var::Matrix{T}        # q x n_time diagonal of Var(eps_t | y)
end

"Run the filter once and store everything the backward passes need (no data dependence)."
function _gain_store(A::Matrix{T}, B::Matrix{T}, C::Matrix{T}, P0::Matrix{T}, masks::Vector{BitVector}) where {T}
    n_time = length(masks); n = size(A, 1); q = size(B, 2)
    BB = B * B'; P = copy(P0)
    K = Vector{Matrix{T}}(undef, n_time); iF = similar(K); L = similar(K)
    for t in 1:n_time
        m = masks[t]
        if !any(m)
            K[t] = zeros(T, n, 0); iF[t] = zeros(T, 0, 0); L[t] = copy(A)
            P = A * P * A' + BB
            continue
        end
        Ct = C[m, :]
        F = Ct * P * Ct'
        iFt = inv(Symmetric((F + F') / 2))
        Kt = P * Ct' * iFt
        K[t] = Kt; iF[t] = Matrix(iFt); L[t] = A - A * Kt * Ct
        P = A * P * L[t]' + BB
    end
    # analytic smoother variance of the shocks: Var(eps_t | y) = I - B' N_{t-1} B, N from the backward recursion
    N = zeros(T, n, n); sv = zeros(T, q, n_time)
    for t in n_time:-1:1
        m = masks[t]
        if any(m)
            Ct = C[m, :]
            N = Ct' * iF[t] * Ct + L[t]' * N * L[t]
        else
            N = L[t]' * N * L[t]
        end
        sv[:, t] = diag(Matrix{T}(I, q, q) - B' * N * B)
    end
    return GainStore(masks, K, iF, L, sv)
end

"E[eps | data] for data in deviations (NaN = missing), using stored gains. Same recursions as smoother_missing.jl."
function _smoothed_shocks(gs::GainStore{T}, A::Matrix{T}, B::Matrix{T}, C::Matrix{T}, data::AbstractMatrix) where {T}
    n_time = length(gs.masks); n = size(A, 1); q = size(B, 2)
    a = zeros(T, n); v = Vector{Vector{T}}(undef, n_time)
    for t in 1:n_time
        m = gs.masks[t]
        if !any(m)
            v[t] = T[]; a = A * a; continue
        end
        vt = data[m, t] .- C[m, :] * a
        v[t] = vt
        a = A * (a + gs.K[t] * vt)
    end
    r = zeros(T, n); eps = zeros(T, q, n_time)
    for t in n_time:-1:1
        m = gs.masks[t]
        if any(m)
            r = C[m, :]' * (gs.iF[t] * v[t]) + gs.L[t]' * r
        else
            r = gs.L[t]' * r
        end
        eps[:, t] = B' * r
    end
    return eps
end

"""
    simulation_smoother_draws(A, B, C, P0, data_in_deviations, M, rng) -> (draws, smoothed, shock_var)

`draws` is q x n_time x M: M draws from p(eps | y). `smoothed` = E[eps | y]; `shock_var` = diagonal of Var(eps_t | y).
"""
function simulation_smoother_draws(A::Matrix{T}, B::Matrix{T}, C::Matrix{T}, P0::Matrix{T}, data::Matrix{T},
                                   M::Integer, rng::AbstractRNG) where {T}
    n_time = size(data, 2); n = size(A, 1); q = size(B, 2)
    masks = [BitVector(.!isnan.(view(data, :, t))) for t in 1:n_time]
    gs = _gain_store(A, B, C, P0, masks)
    ehat = _smoothed_shocks(gs, A, B, C, data)
    cP0 = cholesky(Symmetric(P0)).L
    draws = zeros(T, q, n_time, M)
    yplus = similar(data)
    for j in 1:M
        x = cP0 * randn(rng, n)
        ep = randn(rng, q, n_time)                      # eps+_1 is drawn but does not enter x_1 (x_1 ~ N(0, P0))
        for t in 1:n_time
            t > 1 && (x = A * x + B * ep[:, t])
            yt = C * x
            for i in eachindex(yt)
                yplus[i, t] = masks[t][i] ? yt[i] : T(NaN)
            end
        end
        draws[:, :, j] = ep .+ ehat .- _smoothed_shocks(gs, A, B, C, yplus)
    end
    return draws, ehat, gs.shock_var
end

"log of the Monte Carlo average of the one-sided ELB kernel over smoother draws: log S_hat_M."
function elb_logS_hat(draws::Array{T,3}, em_idx::Integer, elb_indices, sigma) where {T}
    M = size(draws, 3); lk = zeros(T, M)
    std_normal = Distributions.Normal()
    for j in 1:M, t in elb_indices
        lk[j] += logcdf(std_normal, draws[em_idx, t, j] / sigma)
    end
    mx = maximum(lk)
    return mx + log(sum(exp.(lk .- mx)) / M)
end

"""
    logposterior_pm(theta, data, model, config, M, rng) -> (total, components)

Pseudo-marginal log posterior: log prior + log likelihood + log S_hat_M (ELB one-sided kernel) + IRF prior.
Same prior, likelihood, determinacy check and smoother inputs as `logposterior`; only the ELB term differs
(Monte Carlo average over the simulation smoother instead of the kernel at the smoothed shocks).
"""
function logposterior_pm(theta_estimated::AbstractVector, data::KeyedArray, model, config::ELBConfig, M::Integer, rng::AbstractRNG)
    ninf = (-Inf, (lp = -Inf, ll = -Inf, logS = -Inf, logK_plugin = -Inf, irf = -Inf))
    return try
        lp = _select_logprior(config)(theta_estimated)
        isfinite(lp) || return ninf
        parameters = _select_combine(config)(theta_estimated)
        is_determinate(model, parameters) || return ninf
        A, B, C, dd, observables, state_variables, shocks_axis, opts, state_indices =
            _solution_matrices_missing(model, parameters, data, config)
        P0 = _initial_covariance(model, parameters, A, B, config, opts, state_indices)
        res = _kalman_filter_smoother_missing(A, B, C, P0, dd, config.presample_periods)
        smooth = SmoothResult(res..., A, B, C, state_variables, observables, shocks_axis)
        em_idx = findfirst(==(:em), shocks_axis)
        draws, _, _ = simulation_smoother_draws(Float64.(A), Float64.(B), Float64.(C), Float64.(P0), Float64.(dd), M, rng)
        logS = elb_logS_hat(draws, em_idx, config.elb_indices, config.elb_scale)
        irf = mp_irf_logprior(smooth, config)
        total = lp + smooth.loglikelihood + logS + irf
        isfinite(total) ? (total, (lp = lp, ll = smooth.loglikelihood, logS = logS,
                                   logK_plugin = elb_nsp_logprior(smooth, config), irf = irf)) : ninf
    catch
        ninf
    end
end
