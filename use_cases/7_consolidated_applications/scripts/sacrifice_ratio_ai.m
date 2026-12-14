function sacrifice_ratio_ai(ndraw)
% 2026-11-18: sacrifice ratio of the AI Great Recession column (ELBNSPHMC/output_ai_gfc, four chains), with the machinery
% of sacrifice_ratio_v3.m (same base model, normalization, H, draws per column; local functions sr and irf_draws copied
% verbatim). The Volcker AI column has the Updated posterior (sec:ai_prior), so it takes the Updated entry.
% Writes output/sw/sacrifice_ratio_ai_summary.csv.
if nargin < 1, ndraw = 500; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare'); dynare_config;
S = fileparts(mfilename('fullpath')); U = fullfile(S, '..', '..');
E = fullfile(U, '6_extended_elb', 'julia_hmc', 'ELBNSPHMC'); out = fullfile(S, '..', 'output', 'sw');
H = 20; tgt = 0.25; floor0 = 0.02;
addpath(fullfile(U, '1_irf_matching', 'SW07 Baseline'));
base = load(fullfile(U, '1_irf_matching', 'SW07 Baseline', 'Smets_Wouters_2007_45', 'Output', 'Smets_Wouters_2007_45_results.mat'), 'M_', 'oo_', 'options_');
rng(20261118); ad = getenv('AI_DIR'); if isempty(ad), ad = 'output_ai_gfc'; end
T = []; for j = 1:4, t = readtable(fullfile(E, ad, sprintf('draws_seed%d.csv', j)), 'VariableNamingRule', 'preserve'); T = [T; t]; end %#ok<AGROW>
rows = randperm(height(T), min(ndraw, height(T)));
[b, kap] = irf_draws(T(rows, :), base, H, tgt, floor0); [s12, s20] = sr(b);
fo = fopen(fullfile(out, 'sacrifice_ratio_ai_summary.csv'), 'w');
fprintf(fo, 'column,n,sr12_med,sr12_p5,sr12_p95,sr20_med,kappa_med\n');
fprintf(fo, 'ai_gfc,%d,%.3f,%.3f,%.3f,%.3f,%.5f\n', numel(s12), median(s12), prctile(s12, 5), prctile(s12, 95), median(s20), median(kap));
fclose(fo);
fprintf('[sr] ai_gfc n=%d SR12 %.2f [%.2f %.2f] SR20 %.2f kappa %.4f\n==SR AI DONE==\n', numel(s12), median(s12), prctile(s12,5), prctile(s12,95), median(s20), median(kap));
end

function [s12, s20] = sr(b)
s12 = sum(-b.y(:, 1:12), 2) / 4 ./ sum(-b.pinf(:, 1:12), 2);
s20 = sum(-b.y(:, 1:20), 2) / 4 ./ sum(-b.pinf(:, 1:20), 2);
end

function [b, kap] = irf_draws(T, base, H, tgt, floor0)
vn = T.Properties.VariableNames; M0 = base.M_; pn = cellstr(M0.param_names); ex = cellstr(M0.exo_names);
b = struct('robs', [], 'y', [], 'pinf', []); kap = [];
iy = find(strcmp(M0.endo_names, 'y')); ir = find(strcmp(M0.endo_names, 'robs')); ip = find(strcmp(M0.endo_names, 'pinfobs'));
em = find(strcmp(ex, 'em')); k2 = M0.nstatic + (1:M0.nspred);
for d = 1:height(T)
    M = M0;
    for k = 1:numel(vn)
        j = find(strcmp(pn, vn{k}), 1); if ~isempty(j), M.params(j) = T{d,k}; continue; end
        e = find(strcmp(ex, regexprep(vn{k}, '^z_', '')), 1); if ~isempty(e), M.Sigma_e(e,e) = T{d,k}^2; end
    end
    try
        [ys, par, info] = evaluate_steady_state(base.oo_.steady_state, base.oo_.exo_steady_state, M, base.options_, false);
        if info(1), continue; end
        M.params = par;
        [dr, info] = resol(0, M, base.options_, base.oo_.dr, ys, base.oo_.exo_steady_state, base.oo_.exo_det_steady_state);
        if info(1), continue; end
    catch
        continue
    end
    x = zeros(M.endo_nbr, H); ov = dr.order_var;
    x(ov, 1) = dr.ghu(:, em) * sqrt(M.Sigma_e(em, em));
    for h = 2:H, x(ov, h) = dr.ghx * x(ov(k2), h-1); end
    if abs(x(ir, 1)) < floor0, continue; end
    s = tgt / x(ir, 1);
    b.robs(end+1, :) = s * x(ir, :); b.y(end+1, :) = s * x(iy, :); b.pinf(end+1, :) = s * x(ip, :);
    tp = M.params(strcmp(pn, 'cprobp')); fp = M.params(strcmp(pn, 'cfc'));
    kap(end+1, 1) = (1 - 0.99 * tp) * (1 - tp) / tp / ((fp - 1) * 10 + 1); %#ok<AGROW>
end
end
