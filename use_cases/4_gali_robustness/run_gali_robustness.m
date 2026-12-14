%% GALI (2015) NK MODEL: ROBUSTNESS EXERCISE FOR NSP PAPER
% Demonstrates the S=K / S!=K distinction on a 3-equation NK model
%
% Three specifications:
%   1. Baseline: no system prior
%   2. System prior on PC slope (parameter-dependent, S=K)
%   3. Narrative system prior on HVD (shock-dependent, S!=K)
%
% Based on Johannes Pfeifer's Dynare example (Gali_2015.mod)
% Adapted for Farkas & Jakab (2026), "Narrative System Priors for DSGEs"

clear; clc; close all;
% Add Dynare portably: skip if already on the path, else DYNARE_PATH, else a
% common install location. Edit the fallback if Dynare lives elsewhere.
if ~exist('dynare', 'file')
    dp = getenv('DYNARE_PATH');
    if isempty(dp) || ~exist(dp, 'dir'), addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..')); NSP_ = config(); dp = NSP_.DYNARE_PATH; end
    if exist(dp, 'dir'), addpath(dp); else, error('Dynare not found; set DYNARE_PATH.'); end
end

results_dir = fullfile(pwd, 'results');
if ~exist(results_dir, 'dir'), mkdir(results_dir); end

%% Step 1: Baseline estimation (no system prior) — also generates data
fprintf('\n=== Step 1: Baseline (no system prior) ===\n');
dynare Gali_2015_baseline noclearall;
baseline_results = struct();
baseline_results.theta  = M_.params(strmatch('theta', M_.param_names, 'exact'));
baseline_results.betta  = M_.params(strmatch('betta', M_.param_names, 'exact'));
baseline_results.alppha = M_.params(strmatch('alppha', M_.param_names, 'exact'));
baseline_results.log_data_density = oo_.MarginalDensity.ModifiedHarmonicMean;
fprintf('Baseline mode: theta=%.4f, betta=%.4f, alppha=%.4f\n', ...
    baseline_results.theta, baseline_results.betta, baseline_results.alppha);
save(fullfile(results_dir, 'baseline_results.mat'), 'baseline_results');

%% Step 2: System prior on PC slope (parameter-dependent, S=K)
fprintf('\n=== Step 2: PC slope system prior (S=K) ===\n');
dynare Gali_2015_sp noclearall;
sp_results = struct();
sp_results.theta  = M_.params(strmatch('theta', M_.param_names, 'exact'));
sp_results.betta  = M_.params(strmatch('betta', M_.param_names, 'exact'));
sp_results.alppha = M_.params(strmatch('alppha', M_.param_names, 'exact'));
sp_results.log_data_density = oo_.MarginalDensity.ModifiedHarmonicMean;
fprintf('SP mode: theta=%.4f, betta=%.4f, alppha=%.4f\n', ...
    sp_results.theta, sp_results.betta, sp_results.alppha);
save(fullfile(results_dir, 'sp_results.mat'), 'sp_results');

%% Step 3: Narrative system prior (shock-dependent, S!=K)
fprintf('\n=== Step 3: Narrative NSP (S!=K) ===\n');
dynare Gali_2015_nsp noclearall;
nsp_results = struct();
nsp_results.theta  = M_.params(strmatch('theta', M_.param_names, 'exact'));
nsp_results.betta  = M_.params(strmatch('betta', M_.param_names, 'exact'));
nsp_results.alppha = M_.params(strmatch('alppha', M_.param_names, 'exact'));
nsp_results.log_data_density = oo_.MarginalDensity.ModifiedHarmonicMean;
if isfield(oo_, 'log_prior_minustemp')
    nsp_results.logSPweight = oo_.log_prior_minustemp.logSPweight;
else
    nsp_results.logSPweight = NaN;
end
fprintf('NSP mode: theta=%.4f, betta=%.4f, alppha=%.4f\n', ...
    nsp_results.theta, nsp_results.betta, nsp_results.alppha);
fprintf('logSPweight = %.4f (should be != 0 for S!=K)\n', nsp_results.logSPweight);
save(fullfile(results_dir, 'nsp_results.mat'), 'nsp_results');

%% Step 4: Summary table
fprintf('\n=== RESULTS SUMMARY ===\n');
fprintf('%-20s %12s %12s %12s\n', 'Parameter', 'Baseline', 'PC slope', 'Narrative NSP');
fprintf('%-20s %12s %12s %12s\n', '', '(no SP)', '(S=K)', '(S!=K)');
fprintf('%-20s %12s %12s %12s\n', repmat('-',1,20), repmat('-',1,12), repmat('-',1,12), repmat('-',1,12));
fprintf('%-20s %12.4f %12.4f %12.4f\n', 'theta (Calvo)', baseline_results.theta, sp_results.theta, nsp_results.theta);
fprintf('%-20s %12.4f %12.4f %12.4f\n', 'betta (discount)', baseline_results.betta, sp_results.betta, nsp_results.betta);
fprintf('%-20s %12.4f %12.4f %12.4f\n', 'alppha (cap share)', baseline_results.alppha, sp_results.alppha, nsp_results.alppha);
fprintf('%-20s %12.4f %12.4f %12.4f\n', 'log data density', baseline_results.log_data_density, sp_results.log_data_density, nsp_results.log_data_density);
fprintf('%-20s %12s %12s %12.4f\n', 'logSPweight', 'n/a', '0 (exact)', nsp_results.logSPweight);

save(fullfile(results_dir, 'all_results.mat'), 'baseline_results', 'sp_results', 'nsp_results');
fprintf('\nResults saved to %s\n', results_dir);
