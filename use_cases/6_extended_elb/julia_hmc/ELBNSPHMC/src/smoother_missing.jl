# smoother_missing.jl
# Missing-data-aware Kalman filter + smoother.
#
# Why this file exists: MacroModelling.jl's `filter_and_smooth` (and our existing
# `_kalman_filter_smoother` in smoother.jl) require complete observation vectors at
# every date. The Bauer--Swanson HF-MP series and the OIS-implied forward rates
# from the rstarBrookings2017 data set are NaN before 2008Q4. The ELB-NSP HMC has
# to filter through those NaNs without breaking.
#
# Algorithm: standard Durbin--Koopman (2012) Kalman filter + smoother with
# *time-varying* observation matrix. At date t, we partition C into the rows
# corresponding to observed entries and apply the Kalman update only on those
# rows. When all observations at t are missing, we run a pure forecast step
# (mean = A*mean, covariance = A*P*A' + B*B'). The backward smoother accumulates
# r and N from observed dimensions only; when nothing is observed at t, the
# update collapses to r_{t-1} = A'*r_t.
#
# This is the standard textbook treatment of missing observations in Gaussian
# state-space models (Durbin and Koopman 2012, Section 4.10), equivalent to
# what Dynare implements when it encounters NaN data (subject to switching to
# the univariate filter for stochastic singularity).
#
# Compatibility: the function signature mirrors `_kalman_filter_smoother`. Both
# Float64 and ForwardDiff.Dual types are supported, so the smoother is still
# differentiable through forward-mode autodiff for the HMC step.

using LinearAlgebra: lu, issuccess, det, diag, dot, I

"""
    _kalman_filter_smoother_missing(A, B, C, P0, data, presample_periods)

Kalman filter + smoother that treats `NaN` entries in `data` as missing
observations. Drop-in replacement for `_kalman_filter_smoother`. Returns the
same nine-tuple in the same order:
`(smoothed_states, smoothed_sds, smoothed_shocks, smooth_decomposition,
  filtered_states, filtered_sds, filtered_shocks, filter_decomposition,
  loglikelihood)`.

At each date `t` only the rows of `C` corresponding to non-`NaN` rows of
`data[:, t]` are used in the Kalman update. The log-likelihood normalization
counts only the observations that were actually used (i.e., excludes the
missing observations and the presample window).
"""
function _kalman_filter_smoother_missing(A::Matrix{T},
                                          B::Matrix{T},
                                          C::Matrix{T},
                                          P0::Matrix{T},
                                          data_in_deviations::Matrix{T},
                                          presample_periods::Int) where {T <: Real}
    q       = size(B, 2)
    n_state = size(A, 1)
    n_obs_total = size(C, 1)
    n_time  = size(data_in_deviations, 2)
    shock_covariance = B * B'

    # Per-date observation mask. A NaN in `data_in_deviations[i, t]` means
    # observable i is missing at date t. We compute the mask up-front so the
    # backward pass does not have to re-discover it.
    obs_masks = Vector{BitVector}(undef, n_time)
    for t in 1:n_time
        col = view(data_in_deviations, :, t)
        obs_masks[t] = BitVector(.!isnan.(col))
    end

    # Storage. Innovations are stored padded with zeros at missing positions so
    # that downstream code (decompositions, output structs) can index them with
    # a fixed shape. Per-date inverse innovation covariances are variable-size
    # so we keep them in a Vector of Matrices.
    innovations             = zeros(T, n_obs_total, n_time)
    filtered_states         = zeros(T, n_state, n_time + 1)
    filtered_covariances    = zeros(T, n_state, n_state, n_time + 1)
    filtered_sds            = zeros(T, n_state, n_time)
    inv_innov_cov_per_t     = Vector{Matrix{T}}(undef, n_time)
    transition_residuals    = zeros(T, n_state, n_state, n_time)
    filtered_shocks         = zeros(T, q, n_time)
    filtered_covariances[:, :, 1] .= P0

    loglik = zero(T)
    total_obs_used = 0

    for t in 1:n_time
        mask = obs_masks[t]
        n_obs_t = sum(mask)

        if n_obs_t == 0
            # No observations: pure forecast. The transition residual is just A
            # (no feedback from data), and the covariance update has no Kalman
            # correction.
            transition_residuals[:, :, t] .= A
            filtered_covariances[:, :, t + 1] .= A * filtered_covariances[:, :, t] * A' + shock_covariance
            filtered_sds[:, t] .= sqrt.(abs.(diag(filtered_covariances[:, :, t + 1])))
            filtered_states[:, t + 1] .= A * filtered_states[:, t]
            inv_innov_cov_per_t[t] = zeros(T, 0, 0)
            # innovations and filtered_shocks remain zero at this date.
            continue
        end

        # Active observation block at this date.
        C_t = C[mask, :]
        y_t = data_in_deviations[mask, t]
        v_t = y_t .- C_t * filtered_states[:, t]
        F_t = C_t * filtered_covariances[:, :, t] * C_t'
        factor = lu(F_t, check = false)
        if !issuccess(factor)
            error("Kalman innovation covariance factorization failed at t=$(t).")
        end
        determinant = det(factor)
        if determinant <= eps(Float64)
            error("Kalman innovation covariance determinant is too small at t=$(t).")
        end
        iF_t = inv(factor)
        inv_innov_cov_per_t[t] = iF_t

        # Pad innovations with zeros at missing rows so the array has fixed shape.
        innovations[mask, t] .= v_t

        gain = filtered_covariances[:, :, t] * C_t' * iF_t          # n_state x n_obs_t
        transition_residuals[:, :, t] .= A - A * gain * C_t          # n_state x n_state
        filtered_covariances[:, :, t + 1] .= A * filtered_covariances[:, :, t] * transition_residuals[:, :, t]' + shock_covariance
        filtered_sds[:, t] .= sqrt.(abs.(diag(filtered_covariances[:, :, t + 1])))
        filtered_states[:, t + 1] .= A * (filtered_states[:, t] + gain * v_t)
        filtered_shocks[:, t]    .= B' * C_t' * iF_t * v_t

        if t > presample_periods
            loglik += log(determinant) + dot(v_t, iF_t * v_t)
            total_obs_used += n_obs_t
        end
    end

    # Filter shock decomposition. Same construction as the full-data smoother;
    # at dates with no observations the contribution from filtered_shocks[:, t]
    # is zero (because the shock estimate is zero), so the decomposition just
    # propagates the previous state forward.
    filter_decomposition = zeros(T, n_state, q + 2, n_time)
    filter_decomposition[:, end, :] .= filtered_states[:, 2:end]
    filter_decomposition[:, 1:q, 1] .= B .* reshape(filtered_shocks[:, 1], 1, q)
    filter_decomposition[:, end - 1, 1] .= filter_decomposition[:, end, 1] - vec(sum(filter_decomposition[:, 1:q, 1], dims = 2))
    for t in 2:n_time
        filter_decomposition[:, 1:q, t] .= A * filter_decomposition[:, 1:q, t - 1]
        filter_decomposition[:, 1:q, t] .+= B .* reshape(filtered_shocks[:, t], 1, q)
        filter_decomposition[:, end - 1, t] .= filter_decomposition[:, end, t] - vec(sum(filter_decomposition[:, 1:q, t], dims = 2))
    end

    # Backward smoother. r and N follow the standard Durbin--Koopman recursion;
    # when no observations are present at date t, the update collapses to
    # r_{t-1} = A' r_t and N_{t-1} = A' N_t A.
    smoothed_states = zeros(T, n_state, n_time)
    smoothed_sds    = zeros(T, n_state, n_time)
    smoothed_shocks = zeros(T, q, n_time)
    r = zeros(T, n_state)
    N = zeros(T, n_state, n_state)

    for t in n_time:-1:1
        mask = obs_masks[t]
        if sum(mask) == 0
            r .= transition_residuals[:, :, t]' * r
            N .= transition_residuals[:, :, t]' * N * transition_residuals[:, :, t]
        else
            C_t = C[mask, :]
            iF_t = inv_innov_cov_per_t[t]
            v_t  = innovations[mask, t]
            r .= C_t' * iF_t * v_t + transition_residuals[:, :, t]' * r
            N .= C_t' * iF_t * C_t + transition_residuals[:, :, t]' * N * transition_residuals[:, :, t]
        end
        smoothed_states[:, t] .= filtered_states[:, t] + filtered_covariances[:, :, t] * r
        smoothed_sds[:, t]    .= sqrt.(abs.(diag(filtered_covariances[:, :, t] - filtered_covariances[:, :, t] * N * filtered_covariances[:, :, t]')))
        smoothed_shocks[:, t] .= B' * r
    end

    # Smoother shock decomposition.
    smooth_decomposition = zeros(T, n_state, q + 2, n_time)
    smooth_decomposition[:, end, :] .= smoothed_states
    smooth_decomposition[:, 1:q, 1] .= B .* reshape(smoothed_shocks[:, 1], 1, q)
    smooth_decomposition[:, end - 1, 1] .= smooth_decomposition[:, end, 1] - vec(sum(smooth_decomposition[:, 1:q, 1], dims = 2))
    for t in 2:n_time
        smooth_decomposition[:, 1:q, t] .= A * smooth_decomposition[:, 1:q, t - 1]
        smooth_decomposition[:, 1:q, t] .+= B .* reshape(smoothed_shocks[:, t], 1, q)
        smooth_decomposition[:, end - 1, t] .= smooth_decomposition[:, end, t] - vec(sum(smooth_decomposition[:, 1:q, t], dims = 2))
    end

    loglikelihood = -(loglik + total_obs_used * log(T(2) * T(pi))) / T(2)
    return smoothed_states, smoothed_sds, smoothed_shocks, smooth_decomposition,
           filtered_states[:, 2:end], filtered_sds, filtered_shocks, filter_decomposition,
           loglikelihood
end


"""
    differentiable_kalman_smoother_missing(model, data, parameter_values; config)

Drop-in replacement for `differentiable_kalman_smoother` that handles missing
observations (NaN entries) in `data`. When `data` contains no NaN values the
two functions return numerically identical output.
"""
function differentiable_kalman_smoother_missing(model, data::KeyedArray, parameter_values::AbstractVector;
                                                 config::ELBConfig = ELBConfig())
    A, B, C, data_in_deviations, observables, state_variables, shocks_axis, opts, state_indices =
        _solution_matrices_missing(model, parameter_values, data, config)
    P0 = _initial_covariance(model, parameter_values, A, B, config, opts, state_indices)
    result = _kalman_filter_smoother_missing(A, B, C, P0, data_in_deviations, config.presample_periods)
    return SmoothResult(result..., A, B, C, state_variables, observables, shocks_axis)
end

differentiable_kalman_smoother_missing(data::KeyedArray, parameter_values::AbstractVector;
                                       config::ELBConfig = ELBConfig()) =
    differentiable_kalman_smoother_missing(load_sw07_model(), data, parameter_values; config = config)


# `_solution_matrices_missing` is identical to `_solution_matrices` except that
# the data-in-deviations step preserves NaNs (the standard version asserts no
# NaNs). Pull it out as a separate function so the standard pipeline does not
# change.
function _solution_matrices_missing(model, parameter_values::AbstractVector, data::KeyedArray, config::ELBConfig)
    opts = MacroModelling.merge_calculation_options(verbose = false)
    # Start every solve from a clean cache. MacroModelling warm-starts from the previous
    # solution; after a failed solve that cached guess can make every later solve fail,
    # so the result would depend on the evaluation history, not only on the parameters.
    MacroModelling.clear_solution_caches!(model, :first_order)
    MacroModelling.solve!(model, opts = opts, algorithm = :first_order)
    if MacroModelling.check_bounds(parameter_values, model)
        error("Parameter vector violates MacroModelling bounds.")
    end

    model_structure = model.constants.post_model_macro
    data_sorted = _sorted_observable_data(data, config.observables)
    observables = collect(axiskeys(data_sorted, 1))
    nsss_labels = [sort(union(model_structure.exo_present, model_structure.var))..., model.equations.calibration_parameters...]
    obs_indices = _checked_indexin(observables, nsss_labels, "observable steady-state labels")

    constants_obj, ss_and_pars, sol, _, solved = MacroModelling.get_relevant_steady_state_and_state_update(
        Val(:first_order), parameter_values, model, opts = opts
    )
    solved || error("MacroModelling did not find a first-order solution.")
    tt = constants_obj.post_model_macro

    all_state_labels = sort(union(tt.aux, tt.var, tt.exo_present))
    obs_idx = _checked_indexin(observables, all_state_labels, "observable model variables")
    observables_and_states = sort(union(tt.past_not_future_and_mixed_idx, obs_idx))
    state_variables = all_state_labels[observables_and_states]
    state_idx = _checked_indexin(tt.past_not_future_and_mixed_idx, observables_and_states, "state variables")
    c_idx = _checked_indexin(sort(obs_idx), observables_and_states, "measurement variables")

    T = eltype(parameter_values)
    selector = zeros(T, length(tt.past_not_future_and_mixed_idx), length(observables_and_states))
    for (row, col) in enumerate(state_idx)
        selector[row, col] = one(T)
    end

    A = sol[observables_and_states, 1:tt.nPast_not_future_and_mixed] * selector
    B = sol[observables_and_states, tt.nPast_not_future_and_mixed + 1:end]
    C = zeros(T, length(c_idx), length(observables_and_states))
    for (row, col) in enumerate(c_idx)
        C[row, col] = one(T)
    end

    # NaN-preserving deviation. The subtraction must propagate NaN values rather
    # than asserting against them.
    dt = T.(collect(data_sorted(observables)))
    ss_obs = reshape(ss_and_pars[obs_indices], :, 1)
    data_in_deviations = similar(dt)
    @inbounds for j in axes(dt, 2), i in axes(dt, 1)
        v = dt[i, j]
        data_in_deviations[i, j] = isnan(v) ? T(NaN) : v - ss_obs[i, 1]
    end

    return A, B, C, data_in_deviations, observables, state_variables, sort(tt.exo), opts, observables_and_states
end
