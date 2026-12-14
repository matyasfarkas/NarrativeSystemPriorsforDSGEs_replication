% run_prior_smoothed_em.m
% Driver: runs the SW07 prior_function on both samples to generate the
% prior-implied smoothed monetary-policy shock distribution. Saves results
% and produces the two-panel chart for §4.1.
%
% Workflow:
%   1. Run Dynare prior_function on baseline (1947Q3-2004Q4) sample
%   2. Extract em_series for each successful prior draw, save to .mat
%   3. Repeat on extended (1947Q3-2025Q4) sample
%   4. Call plot_prior_smoothed_em to generate the two-panel chart
%
% Pre-requisites:
%   - Dynare 6.x installed (adjust the addpath below if needed)
%   - usmodel_data.mat in this folder (baseline sample)
%   - usmodel_data_extended_without_emobs.mat in this folder (extended sample)
%   - compute_prior_smoothed_em.m in this folder (the callback)
%   - sw07_prior_smoothed_em_baseline.mod and sw07_prior_smoothed_em_extended.mod
%
% Output:
%   - sw07_prior_smoothed_em_baseline_results.mat (em_draws, dates)
%   - sw07_prior_smoothed_em_extended_results.mat (em_draws, dates)
%   - LaTeX Draft/Figures/prior_smoothed_em_motivation.pdf and .png
%
% Copyright 2026 Farkas & Jakab.

clear; clc;
here = fileparts(mfilename('fullpath'));
cd(here);

% Allow override of the Dynare path via environment variable for portability.
dynare_path = getenv('DYNARE_PATH');
if isempty(dynare_path)
    addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); dynare_path = NSP_.DYNARE_PATH;
end
if exist(dynare_path, 'dir')
    addpath(dynare_path);
else
    warning('Dynare path %s not found. Set DYNARE_PATH env var or edit this script.', dynare_path);
end

%% ============== Run 1: Baseline sample 1947Q3-2004Q4 ==============
fprintf('\n=========================================================\n');
fprintf('  Run 1/2: Baseline sample (1947Q3-2004Q4, 230 quarters)\n');
fprintf('=========================================================\n');

clear M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
try
    dynare sw07_prior_smoothed_em_baseline noclearall nolog
    extract_and_save_em(oo_, 1947.75:0.25:2004.75, ...
        fullfile(here, 'sw07_prior_smoothed_em_baseline_results.mat'));
catch err
    fprintf('BASELINE FAILED: %s\n', err.message);
end

%% ============== Run 2: Extended sample 1947Q3-2025Q4 ==============
fprintf('\n=========================================================\n');
fprintf('  Run 2/2: Extended sample (1947Q3-2025Q4, 314 quarters)\n');
fprintf('=========================================================\n');

clear M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
try
    dynare sw07_prior_smoothed_em_extended noclearall nolog
    extract_and_save_em(oo_, 1947.75:0.25:2025.75, ...
        fullfile(here, 'sw07_prior_smoothed_em_extended_results.mat'));
catch err
    fprintf('EXTENDED FAILED: %s\n', err.message);
end

%% ============== Plot ==============
fprintf('\n=========================================================\n');
fprintf('  Generating chart\n');
fprintf('=========================================================\n');

try
    plot_prior_smoothed_em
catch err
    fprintf('PLOT FAILED: %s\n', err.message);
end

fprintf('Done.\n');


%% ============== Helper: extract em from prior_function results ==============
function extract_and_save_em(oo_struct, dates, save_path)
    if ~isfield(oo_struct, 'prior_function_results')
        warning('No prior_function_results in oo_; nothing to save.');
        return;
    end
    pfr = oo_struct.prior_function_results;
    N = size(pfr, 1);

    em_draws_raw = [];
    n_success = 0;
    for k = 1:N
        info = pfr{k, 2};
        if isempty(info) || info ~= 0
            continue;
        end
        em_k = pfr{k, 1}(:)';
        em_draws_raw = [em_draws_raw; em_k]; %#ok<AGROW>
        n_success = n_success + 1;
    end

    if n_success == 0
        warning('No successful prior draws; not saving.');
        return;
    end

    T_em = size(em_draws_raw, 2);
    T_dates = numel(dates);
    if T_em ~= T_dates
        warning('em length (%d) mismatches dates (%d); truncating to min.', T_em, T_dates);
        T_use = min(T_em, T_dates);
        em_draws = em_draws_raw(:, 1:T_use);
        dates = dates(1:T_use);
    else
        em_draws = em_draws_raw;
    end

    save(save_path, 'em_draws', 'dates', '-v7.3');
    fprintf('Saved %s (%d successful draws, T=%d)\n', save_path, n_success, size(em_draws,2));
end
