# State-space Kalman filter/smoother for the first-order SW07 solution, written
# in plain Julia so it is ForwardDiff-differentiable end to end (the ELB kernel
# reads smoothed shocks, and NUTS needs the gradient through them). State space,
# all in deviations from steady state:
#     state_{t+1} = A state_t + B eps_t ,   obs_t = C state_t .
# Extension over the plain smoother: an optional per-date measurement-error
# variance (obs_noise, built by _build_obs_noise) softens a distrusted observable
# such as the Wu-Xia shadow rate spliced into robs; zero obs_noise is the exact
# noiseless filter.

# Smoother output. *_decomposition is state x (shock..., deterministic, total) x t
# -- the historical decomposition: each shock's contribution to every state path.
struct SmoothResult{T}
    smoothed_states::Matrix{T}
    smoothed_state_sds::Matrix{T}
    smoothed_shocks::Matrix{T}
    smooth_decomposition::Array{T,3}
    filtered_states::Matrix{T}
    filtered_state_sds::Matrix{T}
    filtered_shocks::Matrix{T}
    filter_decomposition::Array{T,3}
    loglikelihood::T
    A::Matrix{T}
    B::Matrix{T}
    C::Matrix{T}
    state_variables::Vector{Symbol}
    observables::Vector{Symbol}
    shocks_axis::Vector{Symbol}
end

function _checked_indexin(items, universe, label)
    idx = indexin(items, universe)
    missing = items[findall(isnothing, idx)]
    isempty(missing) || error("Unknown $(label): $(missing)")
    return Int.(idx)
end

function _sorted_observable_data(data::KeyedArray, observables::Vector{Symbol})
    return data(sort(observables))
end

# Solve SW07 at these parameters and assemble the (A, B, C) state space plus the
# observed data in deviations from steady state. All index bookkeeping maps
# MacroModelling's variable ordering onto the observables and states we keep.
function _solution_matrices(model, parameter_values::AbstractVector, data::KeyedArray, config::ELBConfig)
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

    dt = T.(collect(data_sorted(observables)))
    data_in_deviations = dt .- reshape(ss_and_pars[obs_indices], :, 1)
    return A, B, C, data_in_deviations, observables, state_variables, sort(tt.exo), opts, observables_and_states
end

function _initial_covariance(model, parameter_values::AbstractVector, A::AbstractMatrix, B::AbstractMatrix, config::ELBConfig, opts, state_indices)
    T = eltype(parameter_values)
    if config.initial_covariance == :diagonal
        return Matrix{T}(I, size(A, 1), size(A, 1)) * T(10)
    elseif config.initial_covariance == :theoretical
        cov = MacroModelling.calculate_covariance(Float64.(parameter_values), model, opts = opts)[1]
        return T.(cov[state_indices, state_indices])
    else
        error("Unsupported initial covariance $(config.initial_covariance). Use :diagonal or :theoretical.")
    end
end

# Forward Kalman filter then backward (RTS-style) smoother. Returns smoothed and
# filtered states/shocks, their sds, the historical decompositions, and the
# Gaussian log likelihood (first `presample_periods` quarters excluded, diffuse
# init). Kept allocation-heavy but branch-simple so ForwardDiff traces cleanly.
function _kalman_filter_smoother(A::Matrix{T}, B::Matrix{T}, C::Matrix{T}, P0::Matrix{T}, data_in_deviations::Matrix{T}, presample_periods::Int; obs_noise::Union{Nothing, AbstractMatrix} = nothing) where {T <: Real}
    q = size(B, 2)
    n_state = size(A, 1)
    n_obs = size(C, 1)
    n_time = size(data_in_deviations, 2)
    shock_covariance = B * B'
    # obs_noise[i, t], when supplied, is the measurement-error variance added to
    # the i-th observable at date t (a soft/distrusted observable). nothing or an
    # all-zero matrix reproduces the noiseless filter exactly.
    obs_noise === nothing || size(obs_noise) == (n_obs, n_time) ||
        error("obs_noise must be $(n_obs)x$(n_time), got $(size(obs_noise)).")

    innovations = zeros(T, n_obs, n_time)
    filtered_states = zeros(T, n_state, n_time + 1)
    filtered_covariances = zeros(T, n_state, n_state, n_time + 1)
    filtered_sds = zeros(T, n_state, n_time)
    inv_innovation_covariances = zeros(T, n_obs, n_obs, n_time)
    transition_residuals = zeros(T, n_state, n_state, n_time)
    filtered_shocks = zeros(T, q, n_time)
    filtered_covariances[:, :, 1] .= P0

    loglik = zero(T)
    for t in 1:n_time
        innovations[:, t] .= data_in_deviations[:, t] - C * filtered_states[:, t]
        innovation_covariance = C * filtered_covariances[:, :, t] * C'
        if obs_noise !== nothing
            for i in 1:n_obs
                innovation_covariance[i, i] += obs_noise[i, t]
            end
        end
        factor = lu(innovation_covariance, check = false)
        if !issuccess(factor)
            error("Kalman innovation covariance factorization failed at t=$(t).")
        end
        determinant = det(factor)
        if determinant <= eps(Float64)
            error("Kalman innovation covariance determinant is too small at t=$(t).")
        end
        inv_innovation_covariances[:, :, t] .= inv(factor)
        gain = filtered_covariances[:, :, t] * C' * inv_innovation_covariances[:, :, t]
        transition_residuals[:, :, t] .= A - A * gain * C
        filtered_covariances[:, :, t + 1] .= A * filtered_covariances[:, :, t] * transition_residuals[:, :, t]' + shock_covariance
        filtered_sds[:, t] .= sqrt.(abs.(diag(filtered_covariances[:, :, t + 1])))
        filtered_states[:, t + 1] .= A * (filtered_states[:, t] + gain * innovations[:, t])
        filtered_shocks[:, t] .= B' * C' * inv_innovation_covariances[:, :, t] * innovations[:, t]

        if t > presample_periods
            loglik += log(determinant) + dot(innovations[:, t], inv_innovation_covariances[:, :, t] * innovations[:, t])
        end
    end

    filter_decomposition = zeros(T, n_state, q + 2, n_time)
    filter_decomposition[:, end, :] .= filtered_states[:, 2:end]
    filter_decomposition[:, 1:q, 1] .= B .* reshape(filtered_shocks[:, 1], 1, q)
    filter_decomposition[:, end - 1, 1] .= filter_decomposition[:, end, 1] - vec(sum(filter_decomposition[:, 1:q, 1], dims = 2))
    for t in 2:n_time
        filter_decomposition[:, 1:q, t] .= A * filter_decomposition[:, 1:q, t - 1]
        filter_decomposition[:, 1:q, t] .+= B .* reshape(filtered_shocks[:, t], 1, q)
        filter_decomposition[:, end - 1, t] .= filter_decomposition[:, end, t] - vec(sum(filter_decomposition[:, 1:q, t], dims = 2))
    end

    smoothed_states = zeros(T, n_state, n_time)
    smoothed_sds = zeros(T, n_state, n_time)
    smoothed_shocks = zeros(T, q, n_time)
    r = zeros(T, n_state)
    N = zeros(T, n_state, n_state)

    for t in n_time:-1:1
        r .= C' * inv_innovation_covariances[:, :, t] * innovations[:, t] + transition_residuals[:, :, t]' * r
        smoothed_states[:, t] .= filtered_states[:, t] + filtered_covariances[:, :, t] * r
        N .= C' * inv_innovation_covariances[:, :, t] * C + transition_residuals[:, :, t]' * N * transition_residuals[:, :, t]
        smoothed_sds[:, t] .= sqrt.(abs.(diag(filtered_covariances[:, :, t] - filtered_covariances[:, :, t] * N * filtered_covariances[:, :, t]')))
        smoothed_shocks[:, t] .= B' * r
    end

    smooth_decomposition = zeros(T, n_state, q + 2, n_time)
    smooth_decomposition[:, end, :] .= smoothed_states
    smooth_decomposition[:, 1:q, 1] .= B .* reshape(smoothed_shocks[:, 1], 1, q)
    smooth_decomposition[:, end - 1, 1] .= smooth_decomposition[:, end, 1] - vec(sum(smooth_decomposition[:, 1:q, 1], dims = 2))
    for t in 2:n_time
        smooth_decomposition[:, 1:q, t] .= A * smooth_decomposition[:, 1:q, t - 1]
        smooth_decomposition[:, 1:q, t] .+= B .* reshape(smoothed_shocks[:, t], 1, q)
        smooth_decomposition[:, end - 1, t] .= smooth_decomposition[:, end, t] - vec(sum(smooth_decomposition[:, 1:q, t], dims = 2))
    end

    loglikelihood = -(loglik + ((n_time - presample_periods) * n_obs) * log(T(2) * T(pi))) / T(2)
    return smoothed_states, smoothed_sds, smoothed_shocks, smooth_decomposition,
        filtered_states[:, 2:end], filtered_sds, filtered_shocks, filter_decomposition, loglikelihood
end

# Build the (n_obs x n_time) measurement-error variance matrix from the config's
# soft-observable fields. Returns nothing when no softening is requested, so the
# smoother takes its noiseless fast path unchanged. `observables` is the sorted
# observable order the smoother uses for the rows of C and the innovations.
function _build_obs_noise(config::ELBConfig, observables::Vector{Symbol}, n_time::Int)
    (config.me_sd > 0 && !isempty(config.me_indices)) || return nothing
    row = findfirst(==(config.me_obs), observables)
    row === nothing && error("Soft observable $(config.me_obs) not among observables $(observables).")
    on = zeros(Float64, length(observables), n_time)
    var = config.me_sd^2
    for t in config.me_indices
        (1 <= t <= n_time) || error("me_indices entry $(t) out of range 1:$(n_time).")
        on[row, t] = var
    end
    return on
end

# Main entry point: parameters + data -> SmoothResult. Differentiable in
# `parameter_values`, so it can be called inside the Turing model.
function differentiable_kalman_smoother(model, data::KeyedArray, parameter_values::AbstractVector; config::ELBConfig = ELBConfig())
    A, B, C, data_in_deviations, observables, state_variables, shocks_axis, opts, state_indices =
        _solution_matrices(model, parameter_values, data, config)
    P0 = _initial_covariance(model, parameter_values, A, B, config, opts, state_indices)
    obs_noise = _build_obs_noise(config, observables, size(data_in_deviations, 2))
    result = _kalman_filter_smoother(A, B, C, P0, data_in_deviations, config.presample_periods; obs_noise = obs_noise)
    return SmoothResult(result..., A, B, C, state_variables, observables, shocks_axis)
end

differentiable_kalman_smoother(data::KeyedArray, parameter_values::AbstractVector; config::ELBConfig = ELBConfig()) =
    differentiable_kalman_smoother(load_sw07_model(), data, parameter_values; config = config)
