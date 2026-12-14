function log_prior_val = Smets_Wouters_2007_45_vix_ext66_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
% VIX-WEIGHTED SYSTEM PRIOR RESTRICTIONS
%
% Extension of Smets_Wouters_2007_45_prior_restrictions.m with time-varying
% prior variance based on VIX (financial stress measure).
%
% KEY MODIFICATION:
%   Instead of constant variance σ², use time-varying:
%   σ²_t = σ²_base · (VIX_t / mean(VIX))^β
%
% RATIONALE:
%   - High VIX (financial stress) → less reliable HF-MP shocks → wider prior
%   - Low VIX (calm markets) → more reliable HF-MP shocks → tighter prior
%   - Motivated by Bundesbank DKP 08/2026 on time-varying HF shock reliability
%
% INPUTS (Dynare standard):
%   M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state,
%   options_, dataset_, dataset_info
%
% OUTPUT:
%   log_prior_val - Log system prior value with normalization weight W(θ)
%
% DEPENDENCIES:
%   - logN_tv_var.m (time-varying variance log-density)
%   - logN_tv_var_cols.m (vectorized version for Monte Carlo)
%   - quarterly_vix.mat (VIX data aligned with HF-MP shocks)
%
% Copyright 2026 Z. Jakab and M. Farkas

warning off
% NOTE: M_, dr, options_ are passed as function arguments by Dynare's dsge_likelihood.
% Do NOT declare them as global — that would shadow the arguments with stale values.
global oo_ estim_params_ bayestopt_

% COMMON-SAMPLE PORT (2026-10-13). Same kernel as Smets_Wouters_2007_45_vix_prior_restrictions.m,
% on the HF-column data (usmodel_data_hfext, first_obs=75 = 1966Q1). Three changes:
%  (1) instrument window by calendar: 1988Q1..2023Q4 = sample rows 89..232; the HF series is the
%      corrected extended instrument (emobs of usmodel_data_hfext, rows 163..306), 2020Q1-Q3 missing;
%  (2) VIX aligned BY DATE (quarterly_vix starts 1990Q1); 1988Q1-1989Q4 have no VIX and get the
%      baseline variance (normalized VIX = 1). The original kernel paired VIX(1:n) with the
%      1988Q1-start shocks by position, i.e. an 8-quarter lead;
%  (3) the W(theta) Monte Carlo uses the simulated smoothed shocks over the SAME rows 89..232
%      (the original used rows 1:n_sp).
%  (4) 2026-10-16: sim_func reads the simulated shocks from DsgeSmoother's innov output (see sim_func).

%% VIX-SPECIFIC PARAMETERS

% Baseline prior variance (σ²_base)
% This is the variance when VIX = mean(VIX)
prior_scale = 1.0;  % Baseline (same as constant-variance version)

% VIX elasticity parameter (β)
% β = 1.0: Linear scaling (variance proportional to VIX)
% β < 1.0: Sublinear (diminishing VIX effect)
% β > 1.0: Superlinear (amplified VIX effect)
beta_vix = 1.0;  % Default: linear

% ALTERNATIVE: Estimate beta_vix as a parameter
% To estimate β, add to estimated_params in .mod file:
%   beta_vix, 1.0, 0, 3, GAMMA_PDF, 1.0, 0.5;
% Then extract here:
%   beta_vix_idx = find(strcmp(M_.param_names, 'beta_vix'));
%   if ~isempty(beta_vix_idx)
%       beta_vix = M_.params(beta_vix_idx);
%   end

%% --- Evaluate smoother once (for log_prior) ---

var_list_     = {'robs'};
xparam1_temp  = get_all_parameters(estim_params_, M_);

% DEBUG: Log sigma_em to verify theta changes between MCMC draws
persistent call_count;
if isempty(call_count), call_count = 0; end
call_count = call_count + 1;
if call_count <= 20 || mod(call_count, 500) == 0
    fprintf('[VIX DEBUG] call=%d, sigma_em=%.6f, sigma_epinf=%.6f, rho_r=%.6f\n', ...
        call_count, xparam1_temp(5), xparam1_temp(6), xparam1_temp(12));
end

[dataset_SP, dataset_infoSP, ~, ~, M_tempSP, options_tempSP, oo_temp_SP, ~, ~] = ...
    dynare_estimation_init(var_list_, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);

[oo_tempSP, ~, ~, ~, ~, ~] = ...
    evaluate_smoother(xparam1_temp, var_list_, M_tempSP, oo_temp_SP, options_tempSP, bayestopt_, estim_params_);

%% --- MP-shock prior ingredients ---

T_start = 89;                 % 1988Q1 with the sample starting 1966Q1 (first_obs=75)
T_end   = 232;                % 2023Q4
n_sp    = T_end - T_start + 1;
gend_chk = numel(oo_tempSP.SmoothedShocks.em);
if gend_chk < T_end
    error('VIX ext66 kernel: smoothed sample length %d < T_end %d (check first_obs=75).', gend_chk, T_end);
end
if n_sp <= 0
    error('T_start=%d is after sample end T_end=%d.', T_start, T_end);
end

% Load HF-MP shocks from mpshocks.mat
% This file contains quarterly_mp_shocks_pruned extracted from emobs variable
persistent hf_ext
if isempty(hf_ext)
    dd = load(fullfile(fileparts(mfilename('fullpath')), 'usmodel_data_hfext.mat'), 'emobs');
    hf_ext = dd.emobs(:);
end
quarterly_mp_shocks_pruned = hf_ext(74 + (T_start:T_end));   % rows 163..306 = 1988Q1..2023Q4

%% --- LOAD VIX DATA (KEY ADDITION) ---

% Load quarterly VIX aligned with HF-MP shock dates
vix_file = fullfile(fileparts(mfilename('fullpath')), ...
                    '../../../data/hf_mp_shocks/quarterly_vix.mat');

if ~exist(vix_file, 'file')
    error(['VIX data not found: %s\n\n' ...
           'Please run extract_vix_data.m first:\n' ...
           '  cd %s\n' ...
           '  extract_vix_data\n'], ...
           vix_file, fileparts(vix_file));
end

load(vix_file, 'quarterly_vix_normalized', 'vix_dates');

% VIX validation - check we have enough data
vix_by_row = ones(n_sp, 1);                       % 1988Q1-1989Q4: baseline variance
k0 = 9;                                            % 1990Q1 is the 9th quarter of the window
vix_by_row(k0:end) = quarterly_vix_normalized(1:(n_sp - k0 + 1));
assert(year(vix_dates(1)) == 1990 && quarter(vix_dates(1)) == 1, 'VIX file must start 1990Q1');
if length(quarterly_vix_normalized) < n_sp - k0 + 1
    error(['VIX data too short.\n' ...
           'Expected at least %d quarters, got %d.\n' ...
           'Check VIX data alignment with HF-MP shocks.'], ...
           n_sp, length(quarterly_vix_normalized));
end

%fprintf('[VIX NSP] VIX data available: %d quarters\n', length(quarterly_vix_normalized));

%% --- Compute time-varying prior (MODIFIED) ---

% CRITICAL FIX: Center both series to focus on co-movement, not levels
% The HF-MP and DSGE shocks have fundamentally different locations and scales
% System prior should penalize deviations from co-movement, not absolute levels

% CRITICAL: Filter out NaN values FIRST, then standardize
hf_shocks_raw = quarterly_mp_shocks_pruned(1:n_sp);
valid_idx = ~isnan(hf_shocks_raw);  % Logical index of non-NaN observations
n_valid = sum(valid_idx);

%fprintf('[VIX NSP] Found %d NaN values in HF-MP shocks, using %d valid observations\n', ...
        % n_sp - n_valid, n_valid);

% Compute mean/std from valid observations only
hf_shock_mean = mean(hf_shocks_raw(valid_idx));
hf_shock_std = std(hf_shocks_raw(valid_idx));

% Standardize ALL observations (including NaN): (x - mean) / std
mu_all = (hf_shocks_raw - hf_shock_mean) ./ hf_shock_std;  % (n_sp x 1), may contain NaN

% Keep only valid observations for system prior
mu = mu_all(valid_idx);  % (n_valid x 1), no NaN

% Baseline prior variance
prior_scale_vix = prior_scale;  % = 1.0

%fprintf('[VIX NSP] HF-MP shock statistics (before centering):\n');
%fprintf('[VIX NSP]   Mean: %.4f, Std: %.4f\n', hf_shock_mean, hf_shock_std);
%fprintf('[VIX NSP] Centered/standardized mu: Mean: %.4f, Std: %.4f\n', ...
        % mean(mu), std(mu));

% Extract smoothed monetary shocks from DSGE - ONLY for valid indices
x_raw_all = oo_tempSP.SmoothedShocks.em(T_start:T_end);  % (n_sp x 1)
x_raw = x_raw_all(valid_idx);  % (n_valid x 1), matching mu
x_raw_mean = mean(x_raw);
x_raw_std = std(x_raw);

% Standardize DSGE shocks by OWN mean/std (same treatment as HF-MP shocks).
% Both series become mean-0, std-1. The VIX-weighted prior then measures
% co-movement in timing and relative magnitudes, not absolute levels.
% Theta-dependence is preserved: different theta produces different smoothed
% shock patterns, changing the shape of x even after standardization.
x = (x_raw - x_raw_mean) ./ x_raw_std;  % (n_valid x 1), own scale

%fprintf('[VIX NSP] DSGE shocks (before centering): Mean: %.4f, Std: %.4f\n', ...
        % x_raw_mean, x_raw_std);
%fprintf('[VIX NSP] Centered/standardized x: Mean: %.4f, Std: %.4f\n', ...
        % mean(x), std(x));

% VIX subset - ONLY for valid indices
vix_subset = vix_by_row(valid_idx);  % (n_valid x 1), date-aligned

% MODIFICATION: Use time-varying variance instead of constant
% Variance: σ²_t = σ²_base · (VIX_t / mean(VIX))^β
% where σ²_base = prior_scale = 1.0 (same as constant-variance version)
log_prior = logN_tv_var(x, mu, vix_subset, prior_scale_vix, beta_vix);

%% --- Cache (avoid collisions across workers) ---

task = getCurrentTask();
if isempty(task)
    cachefile = 'logSPpriorval_vix_ext66.mat';
else
    cachefile = fullfile(tempdir, sprintf('logSPpriorval_vix_worker_%d.mat', task.ID));
end

if exist(cachefile, 'file')
    S = load(cachefile);
else
    S = struct();
end

if isfield(S,'log_prior')
    log_prior_minus1 = S.log_prior;
else
    log_prior_minus1 = 0;
    save(cachefile, "log_prior");
end

have_weight = isfield(S,'logSPweight');

%% --- Recompute SP weight if log_prior changed ---

if ~have_weight || abs(log_prior_minus1 - log_prior) > 1e-16

    %fprintf('[VIX NSP] Recomputing W(θ) with %d MC simulations...\n', 1000);

    Simnum = 1000;
    smoothed_em_shocks = NaN(n_sp, Simnum);

    seed0 = 12345;

    onWorker   = ~isempty(task);
    canPar     = ~onWorker && license('test','Distrib_Computing_Toolbox');
    useParfor  = false;  % TEMPORARY: Force serial for debugging

    tic
    if useParfor
        % Ensure pool exists
        if isempty(gcp('nocreate'))
            parpool('local');
        end

        % CRITICAL: attach THIS file to the pool
        attach_self_to_pool_once();

        parfor drawi = 1:Simnum
            stream = RandStream('mrg32k3a','Seed',seed0);
            stream.Substream = drawi;
            smoothed_em_shocks(:, drawi) = sim_func( ...
                xparam1_temp, dataset_SP, dataset_infoSP, M_tempSP, oo_tempSP, options_tempSP, ...
                bayestopt_, estim_params_, T_start, T_end, stream);
        end
    else
        % Worker or no Parallel Toolbox: serial fallback
        for drawi = 1:Simnum
            stream = RandStream('mrg32k3a','Seed',seed0);
            stream.Substream = drawi;  % Set substream as property, not constructor arg
            smoothed_em_shocks(:, drawi) = sim_func( ...
                xparam1_temp, dataset_SP, dataset_infoSP, M_tempSP, oo_tempSP, options_tempSP, ...
                bayestopt_, estim_params_, T_start, T_end, stream);
        end
    end

    % Standardize each MC draw by its OWN mean/std (same treatment as x above).
    % This ensures W(θ) measures the probability that random shocks produce
    % the same co-movement pattern with HF-MP, not the same absolute scale.
    smoothed_em_valid = smoothed_em_shocks(valid_idx, :);  % (n_valid x Simnum)
    sim_means = mean(smoothed_em_valid, 1);  % (1 x Simnum)
    sim_stds  = std(smoothed_em_valid, 0, 1);  % (1 x Simnum)
    sim_stds(sim_stds < 1e-10) = 1;  % guard against zero variance
    smoothed_em_shocks_valid = (smoothed_em_valid - sim_means) ./ sim_stds;  % (n_valid x Simnum)

    logpdf = logN_tv_var_cols(smoothed_em_shocks_valid, mu, vix_subset, prior_scale_vix, beta_vix);
    logSPweight = -logmeanexp(logpdf);

    elapsed = toc;
    %fprintf('[VIX NSP] W(θ) computation complete in %.2f sec\n', elapsed);
    %fprintf('[VIX NSP] log W(θ) = %.4f\n', logSPweight);

    save(cachefile, "log_prior", "logSPweight");
else
    logSPweight = S.logSPweight;
    %fprintf('[VIX NSP] Reusing cached W(θ): log W(θ) = %.4f\n', logSPweight);
end

log_prior_val = log_prior + logSPweight;

% fprintf('[VIX NSP] log prior = %.4f, log W = %.4f, total = %.4f\n', ...
        % log_prior, logSPweight, log_prior_val);

end


%% ===================== HELPER FUNCTIONS =====================

function attach_self_to_pool_once()
% Attach this .m to the current pool once. Fixes "source code ... could not be found"
% when the file is on a mapped/network drive that workers cannot see.
persistent alreadyAttached
if ~isempty(alreadyAttached) && alreadyAttached
    return
end

p = gcp('nocreate');
if isempty(p)
    return
end

self = which(mfilename); % path to THIS file (with .m)
if ~isempty(self) && exist(self,'file')
    addAttachedFiles(p, {self});
end

alreadyAttached = true;
end


function smoothed_shocks_sp = sim_func(xparam1_temp, dataset_SP, dataset_infoSP, M_tempSP, oo_tempSP, options_tempSP, bayestopt_, estim_params_, T_start, T_end, stream)

% Declare globals - DsgeSmoother needs these
global M_ oo_ options_

% Temporarily set globals to passed values for Dsg eSmoother
M_ = M_tempSP;
oo_ = oo_tempSP;
options_ = options_tempSP;

sim_periods = size(dataset_SP.data, 1);
sim_drop    = 100;
T           = sim_periods + sim_drop;

% Simulate shocks: (T x exo_nbr), with covariance Sigma_e
eps0       = randn(stream, T, M_tempSP.exo_nbr);
L          = chol(M_tempSP.Sigma_e,'lower');
true_shocks = eps0 * L;

% Simulate
y_sim = simult_(M_tempSP,options_tempSP,oo_tempSP.dr.ys,oo_tempSP.dr,true_shocks,options_tempSP.order); %baseline simulation

% Drop burn-in, keep last sim_periods
y_sim = y_sim(:, end - sim_periods + 1:end);  % endo_nbr x sim_periods

% Build simulated dataset preserving missing pattern
[tf, ivar] = ismember(dataset_SP.name, cellstr(M_tempSP.endo_names));
if any(~tf)
    error('One of dataset_SP.name does not exist in M_tempSP.endo_names.');
end

y_store = y_sim(ivar, :).';  % sim_periods x nvars
nanmask = isnan(dataset_SP.data);
y_store(nanmask) = NaN;

dataset_sim = dseries(y_store, dataset_SP.dates, dataset_SP.name);

% Smooth - ensure globals are properly set for DsgeSmoother
% DsgeSmoother internally accesses options_ as global
[atT,innov,measurement_error,updated_variables,ys,trend_coeff,aK,~,~,P,PK,decomp,Trend,state_uncertainty,oo_sim,bayestopt_sim] = ...
    DsgeSmoother(xparam1_temp, dataset_sim.nobs, transpose(dataset_sim.data), ...
    dataset_infoSP.missing.aindex, dataset_infoSP.missing.state, ...
    M_, oo_, options_, bayestopt_, estim_params_);

% FIX 2026-10-16: DsgeSmoother does not write oo_.SmoothedShocks; oo_sim.SmoothedShocks.em was the OBSERVED-data
% smoothed shock carried in the input oo_, so every draw equalled the data and W(theta) cancelled the kernel exactly.
% The simulated draw's smoothed shocks are the 2nd output (innov, exo_nbr x gend).
smoothed_shocks = innov(strcmp(cellstr(M_tempSP.exo_names), 'em'), :).';
smoothed_shocks_sp = smoothed_shocks(T_start:T_end);

end


function y = logmeanexp(a)
% Numerically stable computation of log(mean(exp(a)))
m = max(a);
y = m + log(mean(exp(a - m)));
end
