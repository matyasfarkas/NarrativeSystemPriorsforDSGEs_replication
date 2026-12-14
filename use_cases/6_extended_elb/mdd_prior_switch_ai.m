function mdd_prior_switch_ai()
% 2026-11-18: copy of mdd_prior_switch.m for the AI column (mdd_prior_switch_ai.csv from ai_postprocess.jl).
% 2026-11-17: Dynare log prior at the draws written by mdd_prior_switch_export.jl, and the correction that moves the
% Julia-prior log MDD of compute_mdd.jl to the Dynare prior of the other columns (see the header of the .jl file).
% The Dynare prior is that of the Updated run (sw07_updated_s66r_f66): same SW07 prior as Published, IRF, HF and r*.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..')); config('dynare'); dynare_config;
here = fileparts(mfilename('fullpath'));
r = load(fullfile(here, 'sw07_updated_s66r_f66', 'Output', 'sw07_updated_s66r_f66_results.mat'), 'bayestopt_'); b = r.bayestopt_;
nm = regexprep(b.name, '^SE_', '');
for c = {'ai'}
    T = readtable(fullfile(here, sprintf('mdd_prior_switch_%s.csv', c{1})));
    X = zeros(height(T), numel(nm)); for j = 1:numel(nm), X(:, j) = T.(nm{j}); end
    lpD = zeros(height(T), 1);
    for i = 1:height(T), lpD(i) = priordens(X(i, :)', b.pshape, b.p6, b.p7, b.p3, b.p4, 1); end
    d = T.lpJ - lpD;
    if strcmp(c{1}, 'upd'), m = max(d); adj = -(m + log(mean(exp(d - m))));
    else, m = max(-d); adj = m + log(mean(exp(-d - m))); end
    fprintf('[switch] %s: d = log pi_J - log pi_D mean %.3f sd %.3f min %.3f max %.3f; correction to log MDD %.3f\n', ...
        c{1}, mean(d(isfinite(d))), std(d(isfinite(d))), min(d), max(d), adj);
end
disp('==SWITCH AI DONE==')
end
