function sacrifice_ratio_v3(ndraw)
% 2026-11-13 v3: adds r* (draws_rstar66_10k.csv, 1966-2025) and VIX from the 1966-2025 importance sample (draws_vix66_is.csv,
% logw weights, vix66_full_weights.m) as the last two columns. Writes output/sw/sacrifice_ratio_v3_summary.csv.
% 2026-11-12 copy of sacrifice_ratio_sw.m for the common-sample table: r* dropped; ELB and E+I re-estimated on 1966-2025
% (output_elb_full_ext, output_ei_full); VIX at its mode (point_vix66.csv). Writes output/sw/sacrifice_ratio_v3_summary.csv.
% 2026-11-11: sacrifice ratio of a monetary-policy shock across the specifications of Table tab:nsp_applications, with the
% IRF machinery of plot_irf_comparison_sw.m (same base model, same 100bp-annualized normalization, same draw files), plus
% the 1979Q4 Volcker narrative on 1966-2025 and the exact S/D posterior. Sacrifice ratio over H quarters:
%   SR_H = [sum_{k<H} -y_k / 4] / [sum_{k<H} -pinf_k]   (percent-years of output lost per percentage-point-year of
% annualized inflation reduction: numerator in percent-years, denominator sum of quarterly pp = point-years at annual rate).
% Also: kappa per draw, the prior-predictive SR, the SR of the Canova et al. VAR target, and a counterfactual that moves
% parameter blocks one at a time from the Published to the Updated posterior mean. Writes output/sw/sacrifice_ratio_*.csv.
if nargin < 1, ndraw = 500; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare'); dynare_config;
S = fileparts(mfilename('fullpath')); U = fullfile(S, '..', '..'); P = fullfile(S, '..', 'fit_eval', 's66final');
E = fullfile(U, '6_extended_elb', 'julia_hmc', 'ELBNSPHMC'); out = fullfile(S, '..', 'output', 'sw');
H = 20; tgt = 0.25; floor0 = 0.02;
addpath(fullfile(U, '1_irf_matching', 'SW07 Baseline'));
base = load(fullfile(U, '1_irf_matching', 'SW07 Baseline', 'Smets_Wouters_2007_45', 'Output', 'Smets_Wouters_2007_45_results.mat'), 'M_', 'oo_', 'options_');
rng(20261111);
C = {'publ', fullfile(P, 'draws_publ_10k.csv'); 'upd', fullfile(P, 'draws_upd66_10k.csv'); 'irf', fullfile(P, 'draws_irf66_10k.csv'); ...
     'hf', fullfile(P, 'draws_hf66_10k.csv'); 'shadow', fullfile(P, 'draws_shadow66_10k.csv'); ...
     'elb25', {fullfile(E, 'output_elb_full_ext', 'draws_seed20261131.csv'), fullfile(E, 'output_elb_full_ext', 'draws_seed20261132.csv'), fullfile(E, 'output_elb_full_ext', 'draws_seed20261133.csv'), fullfile(E, 'output_elb_full_ext', 'draws_seed20261134.csv')}; ...
     'ei25', {fullfile(E, 'output_ei_full', 'draws_seed20261121.csv'), fullfile(E, 'output_ei_full', 'draws_seed20261122.csv'), fullfile(E, 'output_ei_full', 'draws_seed20261123.csv'), fullfile(E, 'output_ei_full', 'draws_seed20261124.csv')}; ...
     'volcker25', {fullfile(E, 'output_volcker_full', 'draws_seed1.csv'), fullfile(E, 'output_volcker_full', 'draws_seed2.csv'), ...
                   fullfile(E, 'output_volcker_full', 'draws_seed3.csv'), fullfile(E, 'output_volcker_full', 'draws_seed4.csv')}; ...
     'sd_exact', {fullfile(E, 'output_sd_pt', 'draws_seed1.csv'), fullfile(E, 'output_sd_pt', 'draws_seed2.csv'), ...
                  fullfile(E, 'output_sd_pt', 'draws_seed3.csv'), fullfile(E, 'output_sd_pt', 'draws_seed4.csv')}; ...
     'rstar', fullfile(P, 'draws_rstar66_10k.csv'); 'vix_is', fullfile(P, 'draws_vix66_is.csv')};   % appended last: earlier columns keep their random draws
fo = fopen(fullfile(out, 'sacrifice_ratio_v3_summary.csv'), 'w');
fprintf(fo, 'column,n,sr12_med,sr12_p5,sr12_p95,sr20_med,sr20_p5,sr20_p95,kappa_med,ytr_med,pitr_med,corr_logsr12_logkappa\n');
Tm = struct();
for c = 1:size(C, 1)
    f = C{c,2}; if ~iscell(f), f = {f}; end
    T = []; for j = 1:numel(f), t = readtable(f{j}, 'VariableNamingRule', 'preserve'); T = [T; t]; end %#ok<AGROW>
    if any(strcmp(T.Properties.VariableNames, 'logw'))
        w = exp(T.logw - max(T.logw)); w = w / sum(w); rows = randsample(height(T), ndraw, true, w);
    else
        rows = randperm(height(T), min(ndraw, height(T)));
    end
    [b, kap] = irf_draws(T(rows, :), base, H, tgt, floor0);
    [s12, s20] = sr(b); ok = s12 > 0 & kap > 0;
    r = corr(log(s12(ok)), log(kap(ok)));
    fprintf(fo, '%s,%d,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.5f,%.4f,%.4f,%.3f\n', C{c,1}, numel(s12), median(s12), prctile(s12, 5), prctile(s12, 95), ...
        median(s20), prctile(s20, 5), prctile(s20, 95), median(kap), median(min(b.y, [], 2)), median(min(b.pinf, [], 2)), r);
    fprintf('[sr] %-9s n=%d SR12 %.2f [%.2f %.2f] SR20 %.2f kappa %.4f corr %.2f\n', C{c,1}, numel(s12), median(s12), prctile(s12,5), prctile(s12,95), median(s20), median(kap), r);
    if any(strcmp(C{c,1}, {'publ', 'upd'}))
        vn = T.Properties.VariableNames; m = varfun(@mean, T); m.Properties.VariableNames = vn; Tm.(C{c,1}) = m;
    end
end
% VIX at its mode (two-column name,value file)
t = readtable(fullfile(P, 'point_vix66.csv'), 'ReadVariableNames', false, 'TextType', 'char');
[b, kap] = irf_draws(cell2table(num2cell(t{:,2}'), 'VariableNames', t{:,1}'), base, H, tgt, floor0); [s12, s20] = sr(b);
fprintf(fo, 'vix_mode,1,%.3f,,,%.3f,,,%.5f,%.4f,%.4f,\n', s12, s20, kap, min(b.y), min(b.pinf));
fprintf('[sr] vix mode SR12 %.2f kappa %.4f\n', s12, kap);
% prior predictive (16 horizons only -> SR12)
pr = load(fullfile(U, '1_irf_matching', 'step2_estimate_sw07_with_irf_prior', 'sw07_prior_irf_analysis', 'Output', 'sw07_prior_irf_analysis_results.mat'), 'oo_');
R = pr.oo_.prior_function_results; s = [];
for i = 1:size(R, 1)
    x = R{i, 1}; if isscalar(x) || any(isnan(x(:))), continue; end
    s(end+1) = sum(-x(1, 1:12)) / 4 / sum(-x(2, 1:12)); %#ok<AGROW>
end
fprintf(fo, 'prior,%d,%.3f,%.3f,%.3f,,,,,,,\n', numel(s), median(s), prctile(s, 5), prctile(s, 95));
fprintf('[sr] prior n=%d SR12 median %.2f [%.2f %.2f]; share negative %.3f; share >10 %.3f\n', numel(s), median(s), prctile(s,5), prctile(s,95), mean(s < 0), mean(s > 10));
% Canova et al. VAR target (posterior mean IRF; rows y, pinf, robs)
hf = load(fullfile(U, '1_irf_matching', 'output', 'hf_irfs.mat'));
for h = [12 16]
    if size(hf.irf_var_mean, 2) >= h
        v = sum(-hf.irf_var_mean(1, 1:h)) / 4 / sum(-hf.irf_var_mean(2, 1:h));
        fprintf(fo, 'var_target_mean_h%d,1,%.3f,,,,,,,%.4f,%.4f,\n', h, v, min(hf.irf_var_mean(1, 1:h)), min(hf.irf_var_mean(2, 1:h)));
        fprintf('[sr] VAR target (mean IRF) SR%d %.2f; y trough %.3f pinf trough %.3f robs impact %.3f\n', h, v, min(hf.irf_var_mean(1,1:h)), min(hf.irf_var_mean(2,1:h)), hf.irf_var_mean(3,1));
    end
end
fclose(fo);
% counterfactual: Published posterior mean with one block at its Updated posterior mean
blk = {'price setting (cprobp cindp cfc)', {'cprobp', 'cindp', 'cfc'}; 'wage setting (cprobw cindw csigl)', {'cprobw', 'cindw', 'csigl'}; ...
       'real frictions (chabb csigma csadjcost czcap)', {'chabb', 'csigma', 'csadjcost', 'czcap'}; ...
       'Taylor rule (crpi crr cry crdy)', {'crpi', 'crr', 'cry', 'crdy'}; 'MP shock (crhoms em)', {'crhoms', 'em'}; ...
       'markup shocks (crhopinf cmap epinf crhow cmaw ew)', {'crhopinf', 'cmap', 'epinf', 'crhow', 'cmaw', 'ew'}; ...
       'only cprobp', {'cprobp'}};
fo = fopen(fullfile(out, 'sacrifice_ratio_common_counterfactual.csv'), 'w'); fprintf(fo, 'case,sr12,sr20,kappa,ytrough,pitrough\n');
cases = [{'Published mean', {}}; blk; {'all (Updated mean)', Tm.upd.Properties.VariableNames}];
for k = 1:size(cases, 1)
    t = Tm.publ; for j = 1:numel(cases{k,2}), n = cases{k,2}{j}; if any(strcmp(t.Properties.VariableNames, n)), t.(n) = Tm.upd.(n); end, end
    [b, kap] = irf_draws(t, base, H, tgt, floor0); [s12, s20] = sr(b);
    fprintf(fo, '"%s",%.3f,%.3f,%.5f,%.4f,%.4f\n', cases{k,1}, s12, s20, kap, min(b.y), min(b.pinf));
    fprintf('[sr-cf] %-50s SR12 %.2f SR20 %.2f kappa %.4f ytr %.3f pitr %.3f\n', cases{k,1}, s12, s20, kap, min(b.y), min(b.pinf));
end
fclose(fo); fprintf('==SR DONE==\n');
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
