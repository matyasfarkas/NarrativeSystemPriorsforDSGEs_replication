function log_prior_val = sw07_tvprstar_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
% SW07_TVPRSTAR_PRIOR_RESTRICTIONS
% -------------------------------------------------------------------------
% r* NARRATIVE SYSTEM PRIOR (anchor kernel). Dynare port of the Julia
% `rstar_nsp_logprior` in run_rstar_hmc.jl (ANCHOR_MODE = "quarterly").
%
% Mechanism: run the Kalman smoother at the current theta, read the smoothed
% natural-rate wedge rstar_t, and add an UNNORMALIZED Gaussian penalty pulling
% it toward the imported Farkas-Jakab-Linde (2026) external path:
%
%     log_prior = -0.5 * sum_{t covered} ( (rstar_t - target_q(t)) / sd_q(t) )^2
%
% where target_q / sd_q are the quarterly (annual/4) demeaned external r* path
% and its 68% posterior half-width, from rstar_external.mat.
%
% IMPORTANT -- NO NORMALIZATION WEIGHT. Unlike sw07_elb_prior_restrictions.m,
% the Julia r* anchor adds this term DIRECTLY with no W(theta) Monte-Carlo
% normalizer. So this file does ONE smoother call and no simulation loop.
%
% INPUTS (Dynare 8-arg system-prior signature):
%   M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state,
%   options_, dataset_, dataset_info
% OUTPUT:
%   log_prior_val : scalar log-prior penalty added to the posterior kernel.
%
% DEPENDENCIES:
%   rstar_external.mat  (dt, target_q, sd_q)  -- from extract_rstar_external.m
%   rstar_dynare_meta.mat (dates_raw)          -- from make_rstar_shadow_data.m
%
% ===========================================================================
% FLAG (date alignment): The smoother returns rstar over the ESTIMATION sample
%   (first_obs=75 -> t=1 is 1966Q1). The external path covers 1960Q1-2025Q2.
%   With first_obs=75 the anchored range is therefore 1966Q1-2025Q2 (the 1960-65
%   external quarters are NOT anchored, unlike a first_obs=1 or 1954Q3 run).
%   This differs from the Julia HEADLINE run, whose sample starts 1954Q3 and
%   which anchors from 1960Q1. Anchor coverage = intersection(estimation sample,
%   external path). The alignment below is DATE-BASED (year+quarter), so it is
%   robust to first_obs; but the SET of anchored quarters depends on first_obs.
% ===========================================================================
% Copyright 2026 Z. Jakab and M. Farkas
warning off
global oo_ estim_params_ bayestopt_

%% ---- cached external path + estimation-sample dates ----
persistent ext_dt ext_tq ext_sdq dates_est loaded rstar_pos
if isempty(loaded)
    sd = fileparts(mfilename('fullpath'));

    E = load(fullfile(sd, 'rstar_external.mat'));   % dt, target_q, sd_q
    ext_dt  = E.dt(:);
    ext_tq  = E.target_q(:);
    ext_sdq = E.sd_q(:);

    % Estimation-sample decimal dates. dataset_.dates is a dseries dates object;
    % derive year+quarter for each observation actually used.
    try
        yq = [dataset_.dates.time];          % (nobs x 2) [year quarter]
        yy = double(yq(:,1)); qq = double(yq(:,2));
    catch
        % Fallback: reconstruct from raw meta + first_obs + presample handling.
        Mmeta = load(fullfile(sd, 'rstar_dynare_meta.mat'));  % dates_raw (raw frame)
        fo = options_.first_obs;
        nobs = dataset_.nobs;
        rows = fo : (fo + nobs - 1);
        yy = Mmeta.dates_raw(rows,1); qq = Mmeta.dates_raw(rows,2);
    end
    dates_est = yy + (qq - 1)/4;

    % index of rstar in the endogenous variable list
    rstar_pos = find(strcmp(cellstr(M_.endo_names), 'rstar'));
    if isempty(rstar_pos)
        error('rstar not found in M_.endo_names.');
    end

    loaded = true;
    fprintf('[RSTAR NSP] loaded external path (%d q), estimation sample %d q (%.2f..%.2f)\n', ...
        numel(ext_dt), numel(dates_est), dates_est(1), dates_est(end));
end

%% ---- run the smoother at current theta ----
var_list_    = {'rstar'};
xparam1_temp = get_all_parameters(estim_params_, M_);

[~, ~, ~, ~, M_tempSP, options_tempSP, oo_temp_SP, ~, ~] = ...
    dynare_estimation_init(var_list_, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);

[oo_tempSP, ~, ~, ~, ~, ~] = ...
    evaluate_smoother(xparam1_temp, var_list_, M_tempSP, oo_temp_SP, options_tempSP, bayestopt_, estim_params_);

% Smoothed rstar over the estimation sample (deviation from steady state = the
% state itself, since rstar has zero steady state).
tau = oo_tempSP.SmoothedVariables.rstar(:);      % (nobs x 1)

% Guard length mismatch (e.g. presample handling): align to dates_est length.
n = min(numel(tau), numel(dates_est));
tau        = tau(1:n);
dates_use  = dates_est(1:n);

%% ---- quarterly Gaussian anchor (unnormalized) ----
log_prior = 0.0;
ncov = 0;
for t = 1:n
    j = find(abs(ext_dt - dates_use(t)) < 0.01, 1);
    if isempty(j), continue; end       % quarter not covered by external path
    log_prior = log_prior - 0.5 * ((tau(t) - ext_tq(j)) / ext_sdq(j))^2;
    ncov = ncov + 1;
end

%% ---- debug heartbeat ----
persistent call_count
if isempty(call_count), call_count = 0; end
call_count = call_count + 1;
if call_count <= 20 || mod(call_count, 500) == 0
    fprintf('[RSTAR NSP] call=%d z_rstar=%.4f covered=%d anchor logprior=%.3f\n', ...
        call_count, ...
        M_.params(strcmp(cellstr(M_.param_names),'z_rstar')), ...
        ncov, log_prior);
end

log_prior_val = log_prior;
end
