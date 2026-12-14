# sd_narrative.jl (2026-11-09)
# The supply-demand narrative prior on the 2021-2023 inflation surge, evaluated (a) at the smoothed shocks (plug-in) and
# (b) exactly, by the Monte Carlo average of the kernel over draws from the simulation smoother (sim_smoother.jl).
# Both use joint normalization: the kernel is N(share; 0.5, tau) with no per-theta weight W(theta).
#
# Statistic (identical to the Dynare kernel 3_narrative_restrictions/post_pandemic/postcovid_supplydemand/sd66/
# sw07_postcovid_nsp_prior_restrictions.m, abs_supply_share, classification A with monetary policy in demand):
#   supply = {ea, epinf, ew}, demand = {eb, eg, eqs, em};
#   z_g(t) = contribution of group g's shocks to quarterly inflation (pinfobs), propagated from zero at the sample start;
#   yoy_g(t) = z_g(t) + z_g(t-1) + z_g(t-2) + z_g(t-3) (fewer terms at the sample start, as MATLAB movsum[3 0]);
#   G_abs = sum over t in win of sqrt((yoy_g(t) - yoy_g(ref))^2 + 1e-6), ref = win[1] - 1;
#   share = S_abs / (S_abs + D_abs).

const SD_SUPPLY = (:ea, :epinf, :ew)
const SD_DEMAND = (:eb, :eg, :eqs, :em)

function _group_yoy(A::AbstractMatrix, Bg::AbstractMatrix, epsg::AbstractMatrix, ip::Integer)
    n = size(A, 1); T = size(epsg, 2)
    x = zeros(eltype(A), n); z = zeros(eltype(A), T)
    for t in 1:T
        x = A * x + Bg * view(epsg, :, t)
        z[t] = x[ip]
    end
    yoy = similar(z)
    for t in 1:T
        yoy[t] = sum(z[max(1, t - 3):t])
    end
    return yoy
end

"Supply share of the 2021-2023 surge for one shock path `eps` (q x T, standard-normal units)."
function sd_share(A::AbstractMatrix, B::AbstractMatrix, eps::AbstractMatrix, ip::Integer, si, di, win, soft = 1e-3)
    ys = _group_yoy(A, B[:, si], eps[si, :], ip)
    yd = _group_yoy(A, B[:, di], eps[di, :], ip)
    ref = first(win) - 1
    S = sum(sqrt((ys[t] - ys[ref])^2 + soft^2) for t in win)
    D = sum(sqrt((yd[t] - yd[ref])^2 + soft^2) for t in win)
    return S / (S + D)
end

_normal_logpdf_sd(x, mu, sd) = -log(sd) - 0.5 * log(2pi) - 0.5 * ((x - mu) / sd)^2

"""
    logposterior_sd(theta, data, model, config; mode, tau, win, M, rng) -> (total, components)

mode = :none (no narrative prior), :plugin (kernel at the smoothed shocks) or :pm (log of the Monte Carlo average of the
kernel over M simulation-smoother draws). Same prior, determinacy check and missing-data likelihood as the ELB package.
"""
function logposterior_sd(theta_estimated::AbstractVector, data::KeyedArray, model, config::ELBConfig;
                         mode::Symbol = :pm, tau::Float64 = 0.02, win = 221:232, M::Integer = 50,
                         rng::AbstractRNG = Random.default_rng())
    ninf = (-Inf, (lp = -Inf, ll = -Inf, logS = -Inf, share = NaN))
    return try
        lp = _select_logprior(config)(theta_estimated)
        isfinite(lp) || return ninf
        parameters = _select_combine(config)(theta_estimated)
        is_determinate(model, parameters) || return ninf
        A, B, C, dd, observables, state_variables, shocks_axis, opts, state_indices =
            _solution_matrices_missing(model, parameters, data, config)
        P0 = _initial_covariance(model, parameters, A, B, config, opts, state_indices)
        res = _kalman_filter_smoother_missing(A, B, C, P0, dd, config.presample_periods)
        ll = res[9]
        ip = findfirst(==(:pinfobs), state_variables)
        si = [findfirst(==(s), shocks_axis) for s in SD_SUPPLY]
        di = [findfirst(==(s), shocks_axis) for s in SD_DEMAND]
        share = last(win) <= size(res[3], 2) ? sd_share(A, B, res[3], ip, si, di, win) : NaN   # share needs data through the window
        if mode === :none
            logS = 0.0
        elseif mode === :plugin
            logS = _normal_logpdf_sd(share, 0.5, tau)
        elseif mode === :pm
            draws, _, _ = simulation_smoother_draws(Float64.(A), Float64.(B), Float64.(C), Float64.(P0), Float64.(dd), M, rng)
            lk = [_normal_logpdf_sd(sd_share(A, B, view(draws, :, :, j), ip, si, di, win), 0.5, tau) for j in 1:M]
            mx = maximum(lk); logS = mx + log(sum(exp.(lk .- mx)) / M)
        else
            error("mode must be :none, :plugin or :pm")
        end
        total = lp + ll + logS
        isfinite(total) ? (total, (lp = lp, ll = ll, logS = logS, share = share)) : ninf
    catch
        ninf
    end
end
