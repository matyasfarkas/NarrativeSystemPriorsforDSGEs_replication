# ELBNSPHMC
# Effective-lower-bound narrative system prior for SW07, estimated by Hamiltonian
# Monte Carlo. A ForwardDiff-differentiable Kalman smoother (smoother.jl) recovers
# the monetary-policy shocks, and the ELB kernel -- a soft one-sided belief that
# the MP shock could not be an easing (em >= 0) while the funds rate sat at the
# bound (elb_prior.jl) -- enters the log posterior as a differentiable penalty
# sampled with Turing/NUTS (hmc.jl). Optional add-ons: a shadow-rate soft
# observable (me_sd in config), an MP-IRF prior (irf_mp_prior.jl), and a
# forward-guidance variant with anticipated MP shocks + a missing-data smoother.
#
# File map: config.jl (settings) | data.jl, model.jl (load data + SW07 and FG) |
# smoother.jl (state space + Kalman, soft-observable extension) |
# smoother_missing.jl (Kalman with NaN gaps, for FG/shadow data) |
# elb_prior.jl (the ELB kernel + variants) | irf_mp_prior.jl (optional IRF prior) |
# hmc.jl (posterior + NUTS drivers) | output.jl, diagnostics.jl.
__precompile__(false)

module ELBNSPHMC

using ADTypes
using AxisKeys
using CSV
using DataFrames
using Dates
using DelimitedFiles
using Distributions
using ForwardDiff
using LinearAlgebra
using MAT
using MCMCChains
using MacroModelling
using Optim
using Random
using ReverseDiff
using Serialization
using Statistics
using StatsBase
using Turing

export ELBConfig,
    SmoothResult,
    default_data_path,
    default_fg_data_path,
    load_sw07_data,
    load_sw07_fg_data,
    load_sw07_model,
    load_sw07_fg_model,
    fixed_parameter_names,
    estimated_parameter_names,
    estimated_parameter_names_fg,
    full_parameter_names,
    full_parameter_names_fg,
    fixed_parameter_values,
    default_estimated_start,
    default_estimated_start_fg,
    default_estimated_prior_distributions,
    default_estimated_prior_distributions_fg,
    combine_parameters,
    combine_parameters_fg,
    date_index,
    quarter_labels,
    differentiable_kalman_smoother,
    differentiable_kalman_smoother_missing,
    elb_nsp_logprior,
    logposterior_components,
    logposterior,
    make_elb_model,
    run_smoke_hmc,
    run_full_hmc,
    run_verbose_hmc,
    run_elb_hmc,
    write_run_outputs

const PACKAGE_ROOT = normpath(joinpath(@__DIR__, ".."))

include("config.jl")
include("models/Smets_Wouters_2007_linear.jl")
include("models/Smets_Wouters_2007_linear_fg.jl")
include("data.jl")
include("model.jl")
include("determinacy.jl")
include("smoother.jl")
include("smoother_missing.jl")
include("elb_prior.jl")
include("irf_mp_prior.jl")
include("hmc.jl")
include("output.jl")
include("diagnostics.jl")

end
