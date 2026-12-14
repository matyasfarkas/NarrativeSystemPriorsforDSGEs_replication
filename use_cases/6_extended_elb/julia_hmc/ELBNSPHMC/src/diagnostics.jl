# Dev-time correctness checks, not called by the estimation drivers:
# finite_difference_gradient_check compares the ForwardDiff posterior gradient
# against central differences; macro_modelling_smoother_equivalence checks the
# in-house smoother against MacroModelling's reference smoother (requires
# :theoretical initial covariance).

function finite_difference_gradient_check(theta::AbstractVector = default_estimated_start();
                                          data = load_sw07_data(),
                                          model = load_sw07_model(),
                                          config::ELBConfig = ELBConfig(),
                                          indices::AbstractVector{Int} = [1, 5, 18, 27],
                                          step::Float64 = 1e-5)
    f(x) = logposterior(x, data(config.observables), model, config)
    ad_gradient = ForwardDiff.gradient(f, theta)
    fd_gradient = Dict{Int, Float64}()
    for i in indices
        plus = copy(theta)
        minus = copy(theta)
        plus[i] += step
        minus[i] -= step
        fd_gradient[i] = (f(plus) - f(minus)) / (2step)
    end
    return ad_gradient, fd_gradient
end

function macro_modelling_smoother_equivalence(theta::AbstractVector = default_estimated_start();
                                              data = load_sw07_data(),
                                              model = load_sw07_model(),
                                              config::ELBConfig = ELBConfig(initial_covariance = :theoretical))
    config.initial_covariance == :theoretical ||
        error("MacroModelling's reference smoother uses theoretical initial covariance.")
    parameters = Float64.(combine_parameters(theta))
    model.parameter_values .= parameters

    A, B, C, data_in_deviations, observables, state_variables, shocks_axis, opts, _ =
        _solution_matrices(model, parameters, data, config)
    local_result = differentiable_kalman_smoother(model, data, parameters; config = config)

    data_dev = KeyedArray(Float64.(data_in_deviations); Variable = observables, Time = axiskeys(data, 2))
    reference_states, reference_shocks, _, _ = MacroModelling.filter_data_with_model(
        model, data_dev, Val(:first_order), Val(:kalman); opts = opts
    )

    model_structure = model.constants.post_model_macro
    reference_state_labels = sort(union(model_structure.aux, model_structure.var, model_structure.exo_present))
    reference_state_idx = _checked_indexin(state_variables, reference_state_labels, "reference smoother states")

    return (
        state_max_abs = maximum(abs.(local_result.smoothed_states .- reference_states[reference_state_idx, :])),
        shock_max_abs = maximum(abs.(local_result.smoothed_shocks .- reference_shocks)),
        robs_max_abs = maximum(abs.(
            local_result.smoothed_states[_state_index(local_result, :robs), :] .-
            reference_states[_checked_indexin([:robs], reference_state_labels, "reference robs")[1], :]
        )),
        n_states_compared = length(state_variables),
        n_shocks_compared = length(shocks_axis),
    )
end
