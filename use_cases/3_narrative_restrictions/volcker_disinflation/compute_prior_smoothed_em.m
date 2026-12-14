function output_cell = compute_prior_smoothed_em(xparam1, M_, options_, oo_, estim_params_, bayestopt_, dataset_, dataset_info)
% COMPUTE_PRIOR_SMOOTHED_EM  Dynare prior_function callback for prior-implied smoothed MP shocks.
% Returns the full smoothed monetary-policy shock series at each prior draw.
%
% Output:
%   output_cell{1,1} = em_series (1 x T vector of smoothed MP shocks)
%   output_cell{1,2} = info flag (0 = success, 1 = failure)
%
% Adapted from compute_prior_volcker_hvd.m for the new §4.1 prior-predictive chart.
%
% Copyright 2026 Farkas & Jakab

T_assumed = size(dataset_.data, 1);
output_cell{1,1} = NaN(1, T_assumed);
output_cell{1,2} = 1;

try
    var_list_ = M_.endo_names;
    [oo_local, M_local, ~, ~, ~, ~] = ...
        evaluate_smoother(xparam1, var_list_, M_, oo_, options_, bayestopt_, estim_params_);

    idx_em = find(strcmp(M_local.exo_names, 'em'));
    if isempty(idx_em)
        return;
    end

    em_series = oo_local.SmoothedShocks.em(:)';
    output_cell{1,1} = em_series;
    output_cell{1,2} = 0;
catch
    % Silently fail on draws that violate BK or numerical issues.
end
end
