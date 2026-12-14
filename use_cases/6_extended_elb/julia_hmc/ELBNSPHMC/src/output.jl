# Run artifacts written by write_run_outputs to the run's output_* directory:
# hmc_chains.csv (all draws), posterior_summary.txt, posterior_parameter_means.csv,
# elb_em_at_posterior_mean.csv (smoothed em + its penalty at each ELB quarter,
# evaluated at the posterior-mean parameters), elb_hmc_export.mat (same for
# MATLAB), and run_metadata.txt (seed, versions, timestamp).

function _as_dataframe_named_tuple(nt)
    return DataFrame(name = String.(collect(keys(nt))), value = string.(collect(values(nt))))
end

function _chain_draws_dataframe(chains)
    return DataFrame(chains)
end

function _posterior_mean_theta(chains)
    par_names = String.(estimated_parameter_names())
    df = DataFrame(chains)
    vals = Float64[]
    df_names = names(df)
    for name in par_names
        if name in df_names
            push!(vals, mean(skipmissing(df[!, name])))
        elseif "theta_estimated[$(length(vals) + 1)]" in df_names
            push!(vals, mean(skipmissing(df[!, "theta_estimated[$(length(vals) + 1)]"])))
        else
            push!(vals, default_estimated_start()[length(vals) + 1])
        end
    end
    return vals
end

function _write_versions(path::AbstractString, config::ELBConfig, run_kind::AbstractString)
    open(path, "w") do io
        println(io, "run_kind = $(run_kind)")
        println(io, "run_timestamp = $(Dates.now())")
        println(io, "seed = $(config.seed)")
        println(io, "julia_version = $(VERSION)")
        println(io, "package_root = $(PACKAGE_ROOT)")
        println(io, "manifest = $(joinpath(PACKAGE_ROOT, "Manifest.toml"))")
        println(io, "MacroModelling = $(Base.pkgversion(MacroModelling))")
        println(io, "Turing = $(Base.pkgversion(Turing))")
        println(io, "MCMCChains = $(Base.pkgversion(MCMCChains))")
    end
end

function write_run_outputs(chains, data::KeyedArray, model, config::ELBConfig; output_dir::AbstractString = joinpath(PACKAGE_ROOT, "output"), run_kind::AbstractString = "full")
    mkpath(output_dir)
    CSV.write(joinpath(output_dir, "hmc_chains.csv"), _chain_draws_dataframe(chains))
    open(joinpath(output_dir, "posterior_summary.txt"), "w") do io
        show(io, MIME"text/plain"(), describe(chains))
        println(io)
    end

    theta_mean = _posterior_mean_theta(chains)
    parameters = combine_parameters(theta_mean)
    smooth = differentiable_kalman_smoother(model, data, parameters; config = config)
    elb_lp = elb_nsp_logprior(smooth, config)
    em_idx = _shock_index(smooth, :em)
    em_at_elb = [smooth.smoothed_shocks[em_idx, t] for t in config.elb_indices]

    CSV.write(
        joinpath(output_dir, "posterior_parameter_means.csv"),
        DataFrame(parameter = String.(estimated_parameter_names()), mean = theta_mean),
    )
    CSV.write(
        joinpath(output_dir, "elb_em_at_posterior_mean.csv"),
        DataFrame(
            elb_index = config.elb_indices,
            em_smoothed = em_at_elb,
            penalty = [logcdf(Distributions.Normal(), e / config.elb_scale) for e in em_at_elb],
        ),
    )
    matwrite(joinpath(output_dir, "elb_hmc_export.mat"), Dict(
        "estimated_parameter_names" => String.(estimated_parameter_names()),
        "posterior_parameter_means" => theta_mean,
        "elb_indices" => Vector{Int}(config.elb_indices),
        "em_at_elb" => Vector{Float64}(em_at_elb),
        "elb_logprior_at_mean" => Float64(elb_lp),
        "elb_scale" => config.elb_scale,
    ))
    _write_versions(joinpath(output_dir, "run_metadata.txt"), config, run_kind)
    return output_dir
end
