function ll_sr_scatter(ndraw)
% 2026-12-14: identification diagnostic, Stage 1 (plan we-received-the-following-eager-hopcroft): log likelihood of the
% 7 SW07 observables on 1966Q1-2025Q4 (fit_eval.mod, presample 4, nobs 240, the evaluator of fit_eval_run.m) against the
% sacrifice ratio SR12 and the Phillips-curve slope kappa, over NDRAW evenly spaced posterior draws of Updated, HF, IRF,
% ELB, E+I and S/D. SR12 and kappa as in sacrifice_ratio_v3.m (same base model, 25 bp funds-rate impact, local functions
% copied below, irf_draws now returns the rows it keeps). Check: for ELB and E+I the log likelihood equals the ll stored
% by the Julia chains (same data and likelihood).
% Output: output/sw/ll_sr_draws.csv (column,row,ll,sr12,kappa), output/sw/ll_sr_scatter.{pdf,png}.
if nargin < 1, ndraw = 500; end
maxNumCompThreads(4);
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare'); dynare_config;
S = fileparts(mfilename('fullpath')); U = fullfile(S, '..', '..'); F = fullfile(S, '..', 'fit_eval'); P = fullfile(F, 's66final');
E = fullfile(U, '6_extended_elb', 'julia_hmc', 'ELBNSPHMC'); out = fullfile(S, '..', 'output', 'sw');
% --- likelihood evaluator (as fit_eval_run.m)
here = pwd; cd(F);
dynare fit_eval -DNOBS=240 noclearall nolog
global M_ options_ oo_ bayestopt_ estim_params_ dataset_ dataset_info
assert(dataset_.nobs == 240 && options_.first_obs == 75 && options_.presample == 4);
dnames = [cellstr(M_.exo_names(estim_params_.var_exo(:,1))); cellstr(M_.param_names(estim_params_.param_vals(:,1)))];
pb = prior_bounds(bayestopt_, options_.prior_trunc);
args = {dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, pb, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state};
bt = bayestopt_;   % stay in fit_eval/: its local dyn_first_order_solver.m and bk_check.m and the +fit_eval package must be on the path
% --- IRF base model (as sacrifice_ratio_v3.m)
addpath(fullfile(U, '1_irf_matching', 'SW07 Baseline'));
base = load(fullfile(U, '1_irf_matching', 'SW07 Baseline', 'Smets_Wouters_2007_45', 'Output', 'Smets_Wouters_2007_45_results.mat'), 'M_', 'oo_', 'options_');
C = {'Updated', fullfile(P, 'draws_upd66_10k.csv'); 'HF', fullfile(P, 'draws_hf66_10k.csv'); 'IRF', fullfile(P, 'draws_irf66_10k.csv'); ...
     'ELB', fullfile(P, 'draws_elb66_full.csv'); 'E+I', fullfile(P, 'draws_ei66_full.csv'); 'S/D', fullfile(P, 'draws_sd66_full.csv')};
seeds = struct('ELB', {{'output_elb_full_ext', 20261131:20261134}}, 'EI', {{'output_ei_full', 20261121:20261124}});
fo = fopen(fullfile(out, 'll_sr_draws.csv'), 'w'); fprintf(fo, 'column,row,ll,sr12,kappa\n');
R = struct('col', {}, 'll', {}, 'sr', {}, 'kap', {});
for c = 1:size(C, 1)
    T = readtable(C{c,2}, 'VariableNamingRule', 'preserve'); n = height(T); rows = unique(round(linspace(1, n, ndraw)));
    X = zeros(numel(rows), 36);
    for k = 1:36, X(:, k) = T.(dnames{k})(rows); end
    L = nan(numel(rows), 1); t0 = tic;
    for i = 1:numel(rows), L(i) = evalx(X(i, :)', bt, args); end
    [b, kap, keep] = irf_draws(T(rows, :), base, 20, 0.25, 0.02); s12 = sr(b);
    srv = nan(numel(rows), 1); kv = srv; srv(keep) = s12; kv(keep) = kap;
    for i = 1:numel(rows), fprintf(fo, '%s,%d,%.5f,%.5f,%.6f\n', C{c,1}, rows(i), L(i), srv(i), kv(i)); end
    fprintf('[llsr] %-7s n=%d ll mean %.2f [min %.2f max %.2f] SR12 median %.2f failed ll %d sr %d (%.0fs)\n', C{c,1}, numel(rows), ...
        mean(L, 'omitnan'), min(L), max(L), median(srv, 'omitnan'), sum(isnan(L)), sum(isnan(srv)), toc(t0));
    R(end+1) = struct('col', C{c,1}, 'll', L, 'sr', srv, 'kap', kv); %#ok<AGROW>
    % check against the ll stored by the Julia chains (stacked file row k = seed file ceil(k/4000), row k - 4000*(seed-1))
    sk = regexprep(C{c,1}, '\+', ''); if strcmp(sk, 'EI'), sk = 'EI'; end
    if isfield(seeds, sk)
        d = seeds.(sk); dev = [];
        for i = 1:numel(rows)
            sidx = ceil(rows(i) / 4000); r = rows(i) - 4000 * (sidx - 1);
            Ts = readtable(fullfile(E, d{1}, sprintf('draws_seed%d.csv', d{2}(sidx))), 'VariableNamingRule', 'preserve');
            dev(end+1) = L(i) - Ts.ll(r); %#ok<AGROW>
            if i >= 5, break; end
        end
        fprintf('[llsr] %-7s check vs stored Julia ll at 5 draws: max |diff| %.2e\n', C{c,1}, max(abs(dev)));
    end
end
fclose(fo);
% --- figure: log likelihood (relative to the best draw) against SR12, log scale
f = figure('Units', 'centimeters', 'Position', [2 2 16 10], 'Color', 'w', 'Visible', 'off'); ax = axes(f); hold(ax, 'on');
col = lines(numel(R)); lmax = max(cellfun(@(v) max(v), {R.ll}));
for c = 1:numel(R)
    plot(ax, R(c).sr, R(c).ll - lmax, '.', 'Color', col(c, :), 'MarkerSize', 6, 'DisplayName', R(c).col);
end
set(ax, 'XScale', 'log', 'XTick', [1 1.7 2 3 5 10 15], 'FontSize', 9, 'Box', 'off', 'TickDir', 'out');
xlabel(ax, 'Sacrifice ratio (12 quarters, log scale)'); ylabel(ax, 'Log likelihood, 1966-2025, relative to the best draw');
% the two local modes on 1966-2025 (1_irf_matching/twomode/run_twomode66.m)
M2 = readtable(fullfile(U, '1_irf_matching', 'twomode', 'twomode66_points.csv'), 'TextType', 'string');
mA = M2(M2.point == "mode_from_upd66_mode", :); mB = M2(M2.point == "mode_from_second_mode_orig", :);
plot(ax, mA.sr12, mA.loglik - lmax, 'kp', 'MarkerSize', 11, 'MarkerFaceColor', 'k', 'DisplayName', 'Mode A (Updated)');
plot(ax, mB.sr12, mB.loglik - lmax, 'kh', 'MarkerSize', 11, 'MarkerFaceColor', [1 1 1], 'DisplayName', 'Mode B (second)');
xline(ax, 1.66, ':', 'Published SR', 'FontSize', 8, 'HandleVisibility', 'off');
lg = legend(ax, 'Location', 'southwest', 'Box', 'off'); lg.ItemTokenSize = [8 8];

exportgraphics(f, fullfile(out, 'll_sr_scatter.pdf'), 'ContentType', 'vector'); exportgraphics(f, fullfile(out, 'll_sr_scatter.png'), 'Resolution', 200);
fprintf('==LLSR DONE==\n');
end

function ll = evalx(x, bt, args)
lp = priordens(x, bt.pshape, bt.p6, bt.p7, bt.p3, bt.p4);
try
    [fv, info] = dsge_likelihood(x, args{:}); info1 = info(1);
catch err
    persistent nerr; if isempty(nerr), nerr = 0; end
    nerr = nerr + 1; if nerr <= 2, fprintf('[llsr] dsge_likelihood error: %s\n', err.message); end
    info1 = -1; fv = NaN;
end
if info1 ~= 0, ll = NaN; else, ll = -fv - lp; end
end

function s12 = sr(b)
s12 = sum(-b.y(:, 1:12), 2) / 4 ./ sum(-b.pinf(:, 1:12), 2);
end

function [b, kap, keep] = irf_draws(T, base, H, tgt, floor0)
% as in sacrifice_ratio_v3.m, plus the indices of the rows kept
vn = T.Properties.VariableNames; M0 = base.M_; pn = cellstr(M0.param_names); ex = cellstr(M0.exo_names);
b = struct('robs', [], 'y', [], 'pinf', []); kap = []; keep = [];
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
    keep(end+1, 1) = d; %#ok<AGROW>
end
end
