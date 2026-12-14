function log_prior_val = Smets_Wouters_2007_45_irf_s66t_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
% IRF-MATCHING NARRATIVE SYSTEM PRIOR
% Copyright 2026 Z. Jakab and M. Farkas
%
% System prior: SW07 model IRFs to the monetary policy shock should match
% the proxy-BVAR IRFs identified with Bauer-Swanson HF-MP instruments
% from Canova, Dizioli, Jakab, and Meeks (2026).
%
% For each observable variable v in {dy, pinfobs, robs} and each horizon h:
%   IRF_DSGE(theta, v, h) ~ N(IRF_HF(v, h), sigma_HF(v, h))
%
% Both DSGE and target IRFs are normalized to a 100bp annualized FFR shock
% (= 25bp quarterly robs impact), making the comparison shape-invariant.
%
% KEY THEORETICAL RESULT:
%   Since Psi = IRF_DSGE(theta) depends only on theta (not on epsilon),
%   S(theta;y,s) = K(s|Psi(theta)): a parameter-dependent system prior.
%   No Monte Carlo integration needed.
%
% Loading: HF IRFs must be pre-computed by step1/convert_canova_irfs.m
%   Saved as: ../output/hf_irfs.mat
%   Contains: irf_var_mean (3 x H), irf_var_std (3 x H)
%   Variable order: [dy, pinfobs, robs]
%   Normalization: 100bp annualized FFR shock

warning off;
global oo_ estim_params_ bayestopt_

log_prior = 0;

%% Load HF-identified IRFs (converted by step1/convert_canova_irfs.m)
script_dir = fileparts(mfilename('fullpath'));
hf_irfs_file = fullfile(script_dir, '..', 'output', 'hf_irfs.mat');

% Fallback to CEE Cholesky IRFs if HF file not available
if ~exist(hf_irfs_file, 'file')
    hf_irfs_file = fullfile(script_dir, '..', 'output', 'var_irfs.mat');
end

if ~exist(hf_irfs_file, 'file')
    warning('IRF target file not found. Running without IRF prior.');
    log_prior_val = 0;
    return;
end

persistent irf_var_mean_cached irf_var_std_cached H_cached
if isempty(irf_var_mean_cached)
    var_data = load(hf_irfs_file, 'irf_var_mean', 'irf_var_std', 'H');
    irf_var_mean_cached = var_data.irf_var_mean;
    irf_var_std_cached  = var_data.irf_var_std;
    H_cached            = var_data.H;
end

irf_var_mean = irf_var_mean_cached;
irf_var_std  = irf_var_std_cached;
H = H_cached;

%% Compute DSGE IRFs at current parameter values
% Use solution matrices from dr to compute IRFs analytically
% Variable ordering: use inv_order_var for correct indexing

% Companion form state-space: x_t = A*x_{t-1} + B*eps_t
A = dr.ghx;
B = dr.ghu;

% Find indices for observables in endo list
obs_names = {'y', 'pinfobs', 'robs'};
n_obs = length(obs_names);
idx_obs = zeros(1, n_obs);
for v = 1:n_obs
    tmp = find(strcmp(M_.endo_names, obs_names{v}));
    if isempty(tmp)
        warning('Variable %s not found', obs_names{v});
        log_prior_val = 0;
        return;
    end
    idx_obs(v) = tmp;
end

% Find index of monetary policy shock (em)
idx_em = find(strcmp(M_.exo_names, 'em'));
if isempty(idx_em)
    warning('Shock em not found');
    log_prior_val = 0;
    return;
end

% Get sigma_em (standard deviation of monetary policy shock)
sigma_em = sqrt(M_.Sigma_e(idx_em, idx_em));
if sigma_em <= 0
    sigma_em = 1.0;
end

% Compute IRFs following Dynare's stoch_simul convention:
%   dr.ghx: (n_endo x n_state) maps state vars to all endo (DR ordering)
%   dr.ghu: (n_endo x n_shocks) gives impact response (DR ordering)
%   State variables are the subset of DR-ordered endo indexed by k2(:,1)
n_endo = M_.endo_nbr;
inv_order_var = dr.inv_order_var;

% State variable indices within DR-ordered endo vector
k2 = dr.kstate(find(dr.kstate(:,2) <= M_.maximum_lag+1), [1 2]);
state_var_idx = k2(:,1);

% IRF in DR ordering: impact = ghu(:, idx_em) * sigma_em
irf_dr = zeros(n_endo, H);
irf_dr(:, 1) = B(:, idx_em) * sigma_em;
for h = 2:H
    irf_dr(:, h) = A * irf_dr(state_var_idx, h-1);
end

% Extract observables: inv_order_var(j) gives DR-order index of endo var j
irf_dsge = zeros(n_obs, H);
for v = 1:n_obs
    irf_dsge(v, :) = irf_dr(inv_order_var(idx_obs(v)), :);
end

% Normalize DSGE IRFs to 100bp annualized FFR shock (= 0.25 quarterly robs)
% This makes the comparison with the HF target shape-invariant.
% robs is the 3rd observable; its impact response is irf_dsge(3,1).
robs_impact = irf_dsge(3, 1);
if abs(robs_impact) > 1e-10
    dsge_scale = 0.25 / robs_impact;  % 25bp quarterly = 100bp annualized
    irf_dsge = irf_dsge * dsge_scale;
end

%% Compute log-prior: sum of Normal log-densities
% Prior: IRF_DSGE(theta, v, h) ~ N(IRF_VAR(v, h), sigma_VAR(v, h) / tightness)
% Tightness > 1 sharpens the prior; tightness = 3 gives a "tight" IRF prior
% comparable to the strong-prior regime of CTW (2010).
tightness = 3;
sigma_floor = 0.02;

H_match = min(H, size(irf_var_mean, 2));
for v = 1:n_obs
    for h = 1:H_match
        sigma_h = max(irf_var_std(v, h) / tightness, sigma_floor);
        log_prior = log_prior + log(normpdf(irf_dsge(v, h), irf_var_mean(v, h), sigma_h));
    end
end

%% S(theta;y,s) = K(s|Psi(theta)) for IRF matching
% IRFs are deterministic functions of theta: Psi = Psi(theta), no epsilon.
% The system prior term reduces to S = K(s|Psi(theta)), a parameter-dependent
% system prior (Farkas-Jakab 2026, Section 3).
% No normalization weight, no Monte Carlo integration needed.

logSPweight = 0;
log_prior_val = log_prior + logSPweight;

end
