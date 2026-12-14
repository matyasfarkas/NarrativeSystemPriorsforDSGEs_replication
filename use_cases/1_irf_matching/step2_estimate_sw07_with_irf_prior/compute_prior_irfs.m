function output_cell = compute_prior_irfs(xparam1, M_, options_, oo_, estim_params_, bayestopt_, dataset_, dataset_info)
% COMPUTE_PRIOR_IRFS  Dynare prior_function callback for prior predictive IRFs.
% Computes impulse responses to a monetary policy shock (em) at a given
% parameter draw from the prior. Used to visualize the prior-implied
% distribution of monetary policy transmission.
%
% Compatible with Dynare 7 (uses M_.nstatic/nspred, not dr.kstate).
%
% Returns: output_cell{1,1} = 6 x H_irf matrix.
%          Rows 1-3: [y; pinfobs; robs] normalized to 100bp annualized FFR shock
%          Rows 4-6: [y; pinfobs; robs] unscaled (raw response to one-s.d. MP shock)
%          NaN if model fails to solve.
%          output_cell{1,2} = info flag (0 = success)

H_irf = 20;

% Recompute steady state for current parameter draw
% M_ already has parameters set by execute_prior_posterior_function,
% but oo_.steady_state is stale (from initial parameter values).
try
    [ys, params, info] = evaluate_steady_state(oo_.steady_state, oo_.exo_steady_state, M_, options_, false);
    if info(1) ~= 0
        output_cell{1,1} = NaN(6, H_irf);
        output_cell{1,2} = info(1);
        return;
    end
    M_.params = params;

    % Solve the model with the correct steady state
    [dr, info, M_.params] = resol(0, M_, options_, oo_.dr, ys, ...
        oo_.exo_steady_state, oo_.exo_det_steady_state);
catch
    output_cell{1,1} = NaN(6, H_irf);
    output_cell{1,2} = 1;
    return;
end

if info(1) ~= 0
    output_cell{1,1} = NaN(6, H_irf);
    output_cell{1,2} = info(1);
    return;
end

% Find variable and shock indices (declaration ordering)
% y = output level (matches Canova et al. GDP level IRF)
obs_names = {'y', 'pinfobs', 'robs'};
n_obs = length(obs_names);
idx_obs = zeros(1, n_obs);
for v = 1:n_obs
    idx_obs(v) = find(strcmp(M_.endo_names, obs_names{v}));
end
idx_em = find(strcmp(M_.exo_names, 'em'));

% Shock standard deviation
sigma_em = sqrt(M_.Sigma_e(idx_em, idx_em));
if sigma_em <= 0
    output_cell{1,1} = NaN(6, H_irf);
    output_cell{1,2} = 2;
    return;
end

% Dynare 7 convention for state variable indices in DR ordering:
%   DR ordering: [static, predetermined, both, forward]
%   State vars (predetermined + both) occupy positions nstatic+1 : nstatic+nspred
n_endo = M_.endo_nbr;
k2 = M_.nstatic + (1:M_.nspred);  % state var positions in DR ordering
order_var = dr.order_var;          % maps DR index -> declaration index

% Compute IRFs in declaration ordering (same convention as simult_)
irf_decl = zeros(n_endo, H_irf);

% Impact: dr.ghu is in DR ordering, assign to declaration positions via order_var
irf_decl(order_var, 1) = dr.ghu(:, idx_em) * sigma_em;

% Propagation
for h = 2:H_irf
    yhat = irf_decl(order_var(k2), h-1);           % extract state vars
    irf_decl(order_var, h) = dr.ghx * yhat;         % propagate & assign
end

% Extract observables (already in declaration ordering)
irf_dsge = zeros(n_obs, H_irf);
for v = 1:n_obs
    irf_dsge(v, :) = irf_decl(idx_obs(v), :);
end

% Unscaled IRF: raw response to a one-standard-deviation monetary policy shock
irf_unscaled = irf_dsge;

% Normalize to 100bp annualized FFR shock (= 0.25 quarterly robs)
robs_impact = irf_dsge(3, 1);
if abs(robs_impact) < 1e-10
    output_cell{1,1} = NaN(6, H_irf);
    output_cell{1,2} = 3;
    return;
end
irf_scaled = irf_dsge * (0.25 / robs_impact);

% Stack: rows 1-3 scaled, rows 4-6 unscaled
output_cell{1,1} = [irf_scaled; irf_unscaled];
output_cell{1,2} = 0;

end
