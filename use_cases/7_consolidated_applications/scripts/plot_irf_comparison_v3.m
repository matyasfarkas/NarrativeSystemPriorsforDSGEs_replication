function plot_irf_comparison_v3(ndraw)
% 2026-11-16: Volcker row removed from page 2 (Volcker application cut); Volcker draws still loaded so the summary CSV and
% the random draw selection of the other columns are unchanged.
% 2026-11-13 v3 (user): grey benchmark in every row = Updated (1966-2025), not Published; Updated row shows only its grey
% band and median, Published gets a coloured band. Shadow dropped; r* back (draws_rstar66_10k.csv, solved in the SW07 model
% without the wedge, as in the table); VIX from the 1966-2025 importance sample (draws_vix66_is.csv, logw-weighted
% resample; Kish ESS 45 of 3,000) with bands, moved to page 1 next to HF. Writes Figures/irf_comparison_v3_p{1,2}.pdf
% and output/sw/irf_comparison_v3_summary.csv. Older header follows.
% 2026-11-12 common-sample copy of plot_irf_comparison_sw.m: r* dropped; ELB, E+I and Volcker re-estimated on 1966-2025
% (ELBNSPHMC output_elb_full_ext, output_ei_full, output_volcker_full); S/D from the exact posterior (output_sd_pt) with
% bands. Writes the paper repository Figures/irf_comparison_common_p{1,2}.pdf and output/sw/irf_comparison_v3_summary.csv.
% Two-page monetary-policy IRF comparison on the rebuilt SW07 data (2026-10-29; replaces the inputs of
% NSP/plot_comprehensive_irf_comparison.m, which read the old-data posteriors). Same layout and conventions: columns
% FFR / output / inflation (quarterly pp), shock scaled to +0.25 on robs at impact (100bp annualized), grey band in every
% row = the published SW07 posterior (draws_publ_10k.csv, 1966-2004 original data). Each row = 90/68 bands + median from
% NDRAW (default 500) draws of that column's posterior (s66final/draws_*.csv); S/D and VIX = mode only (S/D has no
% chain; draws_vix_is.csv is the 1966-2004 importance sample). Row (d) adds the Canova et al. HF target (hf_irfs.mat). Prior row = the prior predictive IRFs of
% sw07_prior_irf_analysis (data-independent). Every IRF solves the published SW07 model (SW07 Baseline results.mat) at the
% draw's parameters, as mode_irf in the old script. Writes output/sw/irf_comparison_sw_p{1,2}.{pdf,png} and
% output/sw/irf_comparison_sw_summary.csv. Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 1, ndraw = 500; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config('dynare'); dynare_config;
S = fileparts(mfilename('fullpath')); U = fullfile(S, '..', '..'); P = fullfile(S, '..', 'fit_eval', 's66final');
out = fullfile(S, '..', 'output', 'sw'); if ~exist(out, 'dir'), mkdir(out); end
H = 16; tgt = 0.25; floor0 = 0.02; pc = [5 16 50 84 95];
addpath(fullfile(U, '1_irf_matching', 'SW07 Baseline'));   % +Smets_Wouters_2007_45 package (steady state, dynamic files)
base = load(fullfile(U, '1_irf_matching', 'SW07 Baseline', 'Smets_Wouters_2007_45', 'Output', ...
    'Smets_Wouters_2007_45_results.mat'), 'M_', 'oo_', 'options_');
rng(20261029);
% prior predictive (data-independent)
pr = load(fullfile(U, '1_irf_matching', 'step2_estimate_sw07_with_irf_prior', 'sw07_prior_irf_analysis', 'Output', ...
    'sw07_prior_irf_analysis_results.mat'), 'oo_');
R = pr.oo_.prior_function_results; Z = {};
for i = 1:size(R, 1), x = R{i, 1}; if ~isscalar(x) && ~any(isnan(x(:))), Z{end+1} = x(:, 1:H); end, end %#ok<AGROW>
Z = cat(3, Z{:}); prior = struct('robs', squeeze(Z(3,:,:))', 'y', squeeze(Z(1,:,:))', 'pinf', squeeze(Z(2,:,:))');
fprintf('[irf] prior: %d valid draws\n', size(prior.y, 1));
% posterior columns
J = fullfile(U, '6_extended_elb', 'julia_hmc', 'ELBNSPHMC'); jf = @(d, s) arrayfun(@(k) fullfile(J, d, sprintf('draws_seed%d.csv', k)), s, 'uni', 0);
C = {'publ', {fullfile(P, 'draws_publ_10k.csv')}; 'upd', {fullfile(P, 'draws_upd66_10k.csv')}; 'irf', {fullfile(P, 'draws_irf66_10k.csv')}; ...
     'hf', {fullfile(P, 'draws_hf66_10k.csv')}; 'vix', {fullfile(P, 'draws_vix66_is.csv')}; 'rstar', {fullfile(P, 'draws_rstar66_10k.csv')}; ...
     'elb', jf('output_elb_full_ext', 20261131:20261134); 'ei', jf('output_ei_full', 20261121:20261124); ...
     'volcker', jf('output_volcker_full', 1:4); 'sd', jf('output_sd_pt', 1:4)};
B = struct();
for c = 1:size(C, 1)
    T = []; for j = 1:numel(C{c,2}), T = [T; readtable(C{c,2}{j}, 'VariableNamingRule', 'preserve')]; end %#ok<AGROW>
    if any(strcmp(T.Properties.VariableNames, 'logw'))
        w = exp(T.logw - max(T.logw)); w = w / sum(w); rows = randsample(height(T), ndraw, true, w);
    else
        rows = randperm(height(T), min(ndraw, height(T)));
    end
    B.(C{c,1}) = irf_draws(T(rows, :), base, H, tgt, floor0);
    fprintf('[irf] %-8s %d of %d draws used\n', C{c,1}, size(B.(C{c,1}).y, 1), numel(rows));
end
hf = load(fullfile(U, '1_irf_matching', 'output', 'hf_irfs.mat'));   % Canova et al. HF-identified target (rows y, pinf, robs)
hrow = [3 1 2]; Hh = min(H, size(hf.irf_var_mean, 2));
V = {'robs', 'y', 'pinf'}; ttl = {'Federal funds rate', 'Output', 'Inflation'};
Q = structfun(@(b) pct(b, pc, V), B, 'uni', 0); Qp = pct(prior, pc, V);
% summary csv: median impact / trough / 12q sum of inflation, output trough
fo = fopen(fullfile(out, 'irf_comparison_v3_summary.csv'), 'w');
fprintf(fo, 'column,n_draws,pinf_impact_med,pinf_trough_med,pinf_sum12_med,y_trough_med,y_sum12_med,robs_sum12_med\n');
fn = fieldnames(B);
for k = 1:numel(fn)
    b = B.(fn{k});
    fprintf(fo, '%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n', fn{k}, size(b.y, 1), median(b.pinf(:,1)), median(min(b.pinf, [], 2)), ...
        median(sum(b.pinf(:,1:12), 2)), median(min(b.y, [], 2)), median(sum(b.y(:,1:12), 2)), median(sum(b.robs(:,1:12), 2)));
end
fclose(fo);
% shared y-limits over every posterior band (not the prior)
yl = cell(1, 3);
for v = 1:3
    a = cellfun(@(f) reshape(Q.(f).(V{v})([1 5], :), 1, []), fn, 'uni', 0); a = [a{:}]; yl{v} = lim(a);
end
grey90 = [0.85 0.85 0.85]; grey68 = [0.70 0.70 0.70];
p1 = {'prior', '(a) Prior', [0.45 0.45 0.45]; 'upd', '(b) Updated (1966--2025)', [0 0 0]; ...
      'publ', '(c) Published SW07 (1966--2004)', [0.15 0.30 0.65]; 'irf', '(d) IRF prior (1966--2025)', [0.80 0.10 0.10]; ...
      'hf', '(e) Bauer--Swanson HF (1966--2025)', [0.90 0.45 0.10]; 'vix', '(f) VIX het-HF instrument (1966--2025)', [0.80 0.50 0.10]};
p2 = {'rstar', '(a) r* system prior (1966--2025)', [0.10 0.20 0.60]; ...
      'elb', '(b) ELB sign restr. (1966--2025)', [0.80 0.35 0.10]; 'ei', '(c) ELB + inflation IRF (1966--2025)', [0.75 0.05 0.05]; ...
      'sd', '(d) Supply/demand 50/50 (exact, 1966--2025)', [0 0.55 0.55]};
pages = {p1, 'Standard priors'; p2, 'System priors'};
for g = 1:2
    L = pages{g,1}; f = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 11 2.9*size(L,1)], 'Visible', 'off');
    tl = tiledlayout(f, size(L,1), 3, 'TileSpacing', 'compact', 'Padding', 'compact'); hz = 0:H-1;
    for r = 1:size(L,1)
        for v = 1:3
            ax = nexttile(tl); hold(ax, 'on');
            if strcmp(L{r,1}, 'prior')
                band(ax, hz, Qp.(V{v}), [0.88 0.88 0.95], [0.75 0.75 0.88]); plot(ax, hz, Qp.(V{v})(3,:), '--', 'Color', L{r,3}, 'LineWidth', 1.4);
                ylim(ax, lim(reshape(Qp.(V{v})([1 5],:), 1, [])));
            else
                band(ax, hz, Q.upd.(V{v}), grey90, grey68);   % benchmark = Updated in every row
                q = Q.(L{r,1}).(V{v}); col = L{r,3};
                if strcmp(L{r,1}, 'irf')
                    hz2 = 0:Hh-1; plot(ax, hz2, hf.irf_var_q16(hrow(v),1:Hh), ':', hz2, hf.irf_var_q84(hrow(v),1:Hh), ':', 'Color', [0.12 0.33 0.68], 'LineWidth', 1);
                    plot(ax, hz2, hf.irf_var_mean(hrow(v),1:Hh), '--', 'Color', [0.12 0.33 0.68], 'LineWidth', 1.2);
                end
                if ~strcmp(L{r,1}, 'upd')
                    band(ax, hz, q, 0.75 + 0.25*col, 0.5 + 0.5*col, 0.45);
                end
                plot(ax, hz, q(3,:), '-', 'Color', col, 'LineWidth', 1.8);
                if ~strcmp(L{r,1}, 'upd'), plot(ax, hz, Q.upd.(V{v})(3,:), ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.1); end
                ylim(ax, yl{v});
            end
            plot(ax, hz, 0*hz, '-', 'Color', [0.65 0.65 0.65]); xlim(ax, [0 H-1]); set(ax, 'FontSize', 8); box(ax, 'on');
            if r == 1, title(ax, ttl{v}, 'FontSize', 10); end
            if v == 1, ylabel(ax, L{r,2}, 'FontSize', 8, 'Interpreter', 'none'); end
            if r == size(L,1), xlabel(ax, 'Quarters', 'FontSize', 8); end
        end
    end
    title(tl, {sprintf('Monetary policy shock: %s (100bp annualized FFR shock)', pages{g,2}), ...
        'Grey: Updated posterior (1966--2025) 90/68% (dotted: its median). Colour: specification 90/68% and median.', ['Rebuilt SW07 data.' repmat(' Blue in (d): Canova et al. HF-identified target, mean (dashed) and 68% (dotted).', 1, g==1)]}, 'FontSize', 10);
    exportgraphics(f, fullfile(NSP_.FIG_DIR, sprintf('irf_comparison_v3_p%d.pdf', g)), 'ContentType', 'vector');
    exportgraphics(f, fullfile(out, sprintf('irf_comparison_v3_p%d.png', g)), 'Resolution', 200);
    close(f);
end
fprintf('[irf] wrote %s/irf_comparison_sw_p{1,2}.{pdf,png} and irf_comparison_sw_summary.csv\n', out);
end

function b = irf_draws(T, base, H, tgt, floor0)
vn = T.Properties.VariableNames; M0 = base.M_; pn = cellstr(M0.param_names); ex = cellstr(M0.exo_names);
b = struct('robs', [], 'y', [], 'pinf', []);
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
end
end

function q = pct(b, pc, V)
q = struct(); for v = 1:numel(V), q.(V{v}) = prctile(b.(V{v}), pc, 1); end
end

function band(ax, hz, q, c90, c68, a)
if nargin < 6, a = 1; end
fill(ax, [hz fliplr(hz)], [q(1,:) fliplr(q(5,:))], c90, 'EdgeColor', 'none', 'FaceAlpha', a);
fill(ax, [hz fliplr(hz)], [q(2,:) fliplr(q(4,:))], c68, 'EdgeColor', 'none', 'FaceAlpha', a);
end

function l = lim(a)
lo = min(a); hi = max(a); p = 0.08 * max(hi - lo, 1e-3); l = [min(lo - p, -p) max(hi + p, p)];
end
