# Posterior assembly and the NUTS drivers. The estimation target is
#     parameter prior  +  Gaussian likelihood  +  ELB kernel  [+ optional IRF prior],
# with the ELB kernel (elb_prior.jl) making this an NSP. logposterior is the
# standalone scalar version (mode-finding, gradient checks); the Turing @model is
# the same target for NUTS. The _select_* helpers swap in the FG priors, FG
# parameter packing, and the missing-data smoother when config.use_fg is set.

function _logprior_estimated(theta_estimated::AbstractVector)
    priors = default_estimated_prior_distributions()
    return sum(logpdf(priors[i], theta_estimated[i]) for i in eachindex(priors))
end

# FG variants: pick the FG priors, FG combine_parameters, and missing-data
# smoother when the config flag is set. The Turing model and HMC drivers below
# dispatch on `config.use_fg`.
function _logprior_estimated_fg(theta_estimated::AbstractVector)
    priors = default_estimated_prior_distributions_fg()
    return sum(logpdf(priors[i], theta_estimated[i]) for i in eachindex(priors))
end

_select_logprior(config::ELBConfig) = config.use_fg ? _logprior_estimated_fg : _logprior_estimated
_select_combine(config::ELBConfig)  = config.use_fg ? combine_parameters_fg  : combine_parameters
_select_smoother(config::ELBConfig) = (config.use_fg || config.covid_missing) ? differentiable_kalman_smoother_missing : differentiable_kalman_smoother

function _negative_infinity_like(theta)
    T = eltype(theta)
    return -T(Inf)
end

function logposterior(theta_estimated::AbstractVector, data::KeyedArray, model = load_sw07_model(), config::ELBConfig = ELBConfig())
    return try
        lp = _select_logprior(config)(theta_estimated)
        isfinite(lp) || return _negative_infinity_like(theta_estimated)
        parameters = _select_combine(config)(theta_estimated)
        is_determinate(model, parameters) || return _negative_infinity_like(theta_estimated)   # BK check, 2026-10-19
        smooth = _select_smoother(config)(model, data, parameters; config = config)
        nsp = elb_nsp_logprior(smooth, config)
        total = lp + smooth.loglikelihood + nsp + mp_irf_logprior(smooth, config)
        isfinite(total) ? total : _negative_infinity_like(theta_estimated)
    catch
        _negative_infinity_like(theta_estimated)
    end
end

"""
    logposterior_components(theta, data, model, config) -> NamedTuple

Returns (logprior_theta, loglikelihood, elb_logprior, total). Useful for
smoke-test diagnostics.
"""
function logposterior_components(theta_estimated::AbstractVector, data::KeyedArray,
                                 model = load_sw07_model(), config::ELBConfig = ELBConfig())
    lp_theta = _select_logprior(config)(theta_estimated)
    parameters = _select_combine(config)(theta_estimated)
    smooth = _select_smoother(config)(model, data, parameters; config = config)
    nsp = elb_nsp_logprior(smooth, config)
    irf = mp_irf_logprior(smooth, config)
    return (logprior_theta = lp_theta,
            loglikelihood = smooth.loglikelihood,
            elb_logprior  = nsp,
            irf_logprior  = irf,
            total         = lp_theta + smooth.loglikelihood + nsp + irf)
end

Turing.@model function _elb_turing_model(data, model, config::ELBConfig)
    theta_estimated ~ Turing.arraydist(default_estimated_prior_distributions())
    parameters = combine_parameters(theta_estimated)
    if !is_determinate(model, parameters)   # BK check, 2026-10-19
        Turing.@addlogprob! -Inf
        return
    end
    try
        smooth = _select_smoother(config)(model, data, parameters; config = config)
        Turing.@addlogprob! smooth.loglikelihood + elb_nsp_logprior(smooth, config) + mp_irf_logprior(smooth, config)
    catch
        Turing.@addlogprob! -Inf
    end
end

Turing.@model function _elb_turing_model_fg(data, model, config::ELBConfig)
    theta_estimated ~ Turing.arraydist(default_estimated_prior_distributions_fg())
    parameters = combine_parameters_fg(theta_estimated)
    if !is_determinate(model, parameters)   # BK check, 2026-10-19
        Turing.@addlogprob! -Inf
        return
    end
    try
        smooth = differentiable_kalman_smoother_missing(model, data, parameters; config = config)
        Turing.@addlogprob! smooth.loglikelihood + elb_nsp_logprior(smooth, config)
    catch
        Turing.@addlogprob! -Inf
    end
end

function make_elb_model(data::KeyedArray = load_sw07_data(); model = load_sw07_model(), config::ELBConfig = ELBConfig())
    if config.use_fg
        # FG variant: data includes 6 OIS columns and the model has 6 anticipated shocks.
        return _elb_turing_model_fg(data, model, config)
    else
        return _elb_turing_model(data(config.observables), model, config)
    end
end

function _nuts_sampler(config::ELBConfig)
    # ForwardDiff (ReverseDiff broke gradients through MacroModelling's smoother
    # → lp = -Inf, chain frozen at warm start). max_depth = 6 caps NUTS at
    # 2^6 = 64 leapfrog per iter as a wall-clock bound. Mode-warmed start helps
    # ε grow faster.
    return Turing.NUTS(config.target_accept; max_depth = 6,
                       adtype = ADTypes.AutoForwardDiff())
end

function run_smoke_hmc(; config::ELBConfig = ELBConfig(), data = load_sw07_data(config), model = load_sw07_model())
    Random.seed!(config.seed)
    posterior = make_elb_model(data; model = model, config = config)
    return Turing.sample(
        posterior,
        _nuts_sampler(config),
        Turing.MCMCSerial(),
        config.smoke_samples,
        config.smoke_chains;
        nadapts = config.smoke_adapts,
        progress = true,
    )
end

function run_full_hmc(; config::ELBConfig = ELBConfig(), data = load_sw07_data(config), model = load_sw07_model())
    Random.seed!(config.seed)
    posterior = make_elb_model(data; model = model, config = config)
    return Turing.sample(
        posterior,
        _nuts_sampler(config),
        Turing.MCMCSerial(),
        config.full_samples,
        config.chains;
        nadapts = config.full_adapts,
        progress = true,
    )
end

function run_elb_hmc(; smoke::Bool = lowercase(get(ENV, "NSP_ELB_RUN", "full")) == "smoke",
                       config::ELBConfig = ELBConfig(),
                       output_dir::AbstractString = joinpath(PACKAGE_ROOT, "output"))
    data = load_sw07_data(config)
    model = load_sw07_model()
    chain = smoke ? run_smoke_hmc(config = config, data = data, model = model) :
        run_full_hmc(config = config, data = data, model = model)
    write_run_outputs(chain, data, model, config; output_dir = output_dir, run_kind = smoke ? "smoke" : "full")
    return chain
end

# --- Verbose HMC via per-iteration callback ---
#
# Prints a status line every `print_every` iterations (chain, phase, iter,
# elapsed, rate, eta, lp) and serializes each chain on completion. Avoids
# Turing's TTY-only progress bar (no output to non-TTY).

function _try_metric(sample, sym::Symbol)
    try
        v = getproperty(sample, sym)
        return v
    catch
        return missing
    end
end

function _make_progress_callback(chain_idx::Int, n_total::Int, n_warmup::Int,
                                  start_ref::Ref{Float64}, print_every::Int)
    last_t = Ref(start_ref[])
    return function (rng, model, sampler, sample, state, iteration; kwargs...)
        if iteration == 1 || iteration % print_every == 0 || iteration == n_total
            now = time()
            elapsed = now - start_ref[]
            chunk = now - last_t[]
            last_t[] = now
            rate = elapsed / max(iteration, 1)
            phase = iteration <= n_warmup ? "warmup" : "sample"
            remaining = (n_total - iteration) * rate
            lp = _try_metric(sample, :lp)
            accept = _try_metric(sample, :acceptance_rate)
            nsteps = _try_metric(sample, :n_steps)
            tdepth = _try_metric(sample, :tree_depth)
            step_size = _try_metric(sample, :step_size)
            div_flag = _try_metric(sample, :numerical_error)
            extras = string(
                "  lp=", lp === missing ? "?" : round(Float64(lp); digits=2),
                "  accept=", accept === missing ? "?" : round(Float64(accept); digits=3),
                "  steps=", nsteps === missing ? "?" : nsteps,
                "  tdepth=", tdepth === missing ? "?" : tdepth,
                "  eps=", step_size === missing ? "?" : round(Float64(step_size); digits=4),
                "  div=", div_flag === missing ? "?" : Bool(div_flag),
            )
            @info "[chain $(chain_idx) $(phase)] iter $(iteration)/$(n_total)  chunk=$(round(chunk; digits=1))s  elapsed=$(round(elapsed; digits=1))s  rate=$(round(rate; digits=2))s/it  eta=$(round(remaining/60; digits=1))min$(extras)"
            flush(stdout); flush(stderr)
        end
    end
end

"""
    run_verbose_hmc(; config, output_dir, print_every = 10, run_kind = "verbose")

Sample `config.full_adapts` warmup + `config.full_samples` post-warmup with
NUTS, `config.chains` chains sequentially. Prints a status line every
`print_every` iterations. Serializes each chain to `verbose_chain_<i>.jls` on
completion. Calls `write_run_outputs` at the end.
"""
function run_verbose_hmc(; config::ELBConfig = ELBConfig(),
                          data = load_sw07_data(config), model = load_sw07_model(),
                          output_dir::AbstractString = joinpath(PACKAGE_ROOT, "output_verbose"),
                          print_every::Int = 1,
                          run_kind::AbstractString = "verbose",
                          initial_params::Union{Nothing,AbstractVector} = nothing)
    isdir(output_dir) || mkpath(output_dir)
    Random.seed!(config.seed)
    posterior = make_elb_model(data; model = model, config = config)
    sampler = _nuts_sampler(config)

    n_warmup = config.full_adapts
    n_post   = config.full_samples
    n_total  = n_warmup + n_post
    n_chains = config.chains

    chains_vec = MCMCChains.Chains[]
    overall_start = time()

    for ci in 1:n_chains
        @info "=== Chain $(ci)/$(n_chains): $(n_warmup) warmup + $(n_post) post-warmup ==="
        flush(stdout); flush(stderr)

        start_ref = Ref(time())
        cb = _make_progress_callback(ci, n_total, n_warmup, start_ref, print_every)
        kw = (; nadapts = n_warmup, progress = false, callback = cb,
                discard_initial = n_warmup)
        if initial_params !== nothing
            kw = merge(kw, (; initial_params = collect(initial_params)))
        end
        chain = Turing.sample(posterior, sampler, n_total; kw...)
        push!(chains_vec, chain)

        chain_path = joinpath(output_dir, "verbose_chain_$(ci).jls")
        open(chain_path, "w") do io
            Serialization.serialize(io, chain)
        end
        @info "=== Chain $(ci) done in $(round(time() - start_ref[]; digits=1))s; written to $(chain_path) ==="
        flush(stdout); flush(stderr)
    end

    combined = MCMCChains.chainscat(chains_vec...)
    open(joinpath(output_dir, "verbose_combined.jls"), "w") do io
        Serialization.serialize(io, combined)
    end
    @info "=== All chains done in $(round(time() - overall_start; digits=1))s ==="
    write_run_outputs(combined, data, model, config; output_dir = output_dir, run_kind = run_kind)
    return combined
end
