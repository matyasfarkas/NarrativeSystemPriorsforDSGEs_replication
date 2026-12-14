% 2026-11-19: payoff figure for the Summary of Section 4 (fig:payoff): Phillips-curve slope against the sacrifice ratio
% across the columns of Table 2 (tab:nsp_applications).
%   kappa: posterior means as in Table 2 (6_extended_elb/table_means_common.csv; r*, VIX and AI-G from the ledger
%          LaTeX Draft/redraft_2026-11-09/section4_sources.md), copied here because the columns come from several files.
%   sacrifice ratio: posterior median and 90 percent interval over 500 draws, output/sw/sacrifice_ratio_v3_summary.csv
%          (AI-G: sacrifice_ratio_ai_summary.csv; AI-V has the Updated posterior, so it takes the Updated entry).
% Output: Figures/fig_payoff.pdf in the paper repository.
here = fileparts(mfilename('fullpath'));
out  = fullfile(here, '..', 'output', 'sw');
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); paper = NSP_.FIG_DIR;

lab   = {'Published', 'Updated', 'IRF', 'HF', 'VIX', 'r^*', 'ELB', 'E+I', 'S/D', 'AI-V', 'AI-G'};
key   = {'publ', 'upd', 'irf', 'hf', 'vix_is', 'rstar', 'elb25', 'ei25', 'sd_exact', 'upd', 'ai_gfc'};
kappa = [0.0283 0.0115 0.0039 0.0099 0.0073 0.0286 0.0054 0.0239 0.0152 0.0115 0.0112];
grp   = [0 0 1 2 2 2 2 2 2 2 2];            % 0 benchmark, 1 parameter-dependent, 2 shock-dependent

T  = readtable(fullfile(out, 'sacrifice_ratio_v3_summary.csv'), 'TextType', 'string');
Ta = readtable(fullfile(out, 'sacrifice_ratio_ai_summary.csv'), 'TextType', 'string');
T  = [T(:, {'column', 'sr12_med', 'sr12_p5', 'sr12_p95'}); Ta(:, {'column', 'sr12_med', 'sr12_p5', 'sr12_p95'})];
n = numel(lab); sr = zeros(n, 3);
for i = 1:n
    r = T(T.column == key{i}, :); assert(height(r) == 1, 'missing %s', key{i});
    sr(i, :) = [r.sr12_med, r.sr12_p5, r.sr12_p95];
end

col = [0.35 0.35 0.35; 0.80 0.33 0.10; 0.00 0.45 0.74];
f = figure('Units', 'centimeters', 'Position', [2 2 16 10], 'Color', 'w', 'Visible', 'off');
ax = axes(f); hold(ax, 'on');
xline(ax, kappa(1), ':', 'Color', col(1, :), 'LineWidth', 1);
yline(ax, sr(1, 1), ':', 'Color', col(1, :), 'LineWidth', 1);
for i = 1:n
    if i == 10, continue; end              % AI-V coincides with Updated; labelled with it
    c = col(grp(i) + 1, :);
    plot(ax, [kappa(i) kappa(i)], sr(i, 2:3), '-', 'Color', [c 0.45], 'LineWidth', 1.2);
    plot(ax, kappa(i), sr(i, 1), 'o', 'MarkerFaceColor', c, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
end
dx = 0.0006;
for i = 1:n
    if i == 10, continue; end
    s = lab{i}; if i == 2, s = 'Updated, AI-V'; end
    ha = 'left'; va = 'bottom'; x = kappa(i) + dx; y = sr(i, 1);
    if any(i == [4 6]), ha = 'right'; x = kappa(i) - dx; end          % HF, r*: label to the left
    if i == 2, ha = 'center'; va = 'top'; x = kappa(i); y = sr(i, 2) * 0.97; end   % Updated: below its interval
    if i == 11, y = sr(i, 1) * 1.04; end
    text(ax, x, y, s, 'FontSize', 8, 'HorizontalAlignment', ha, 'VerticalAlignment', va);
end
set(ax, 'YScale', 'log', 'YTick', [1 2 3 5 10 15], 'FontSize', 9, 'Box', 'off', 'TickDir', 'out');
xlim(ax, [0 0.032]); ylim(ax, [1 16]);
xlabel(ax, 'Slope of the Phillips curve, \kappa (posterior mean)');
ylabel(ax, 'Sacrifice ratio (posterior median, log scale)');
h = [plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', col(1, :), 'MarkerEdgeColor', 'w'), ...
     plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', col(2, :), 'MarkerEdgeColor', 'w'), ...
     plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', col(3, :), 'MarkerEdgeColor', 'w')];
legend(ax, h, {'No system prior', 'Parameter-dependent', 'Shock-dependent'}, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
exportgraphics(f, fullfile(paper, 'fig_payoff.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(out, 'fig_payoff.png'), 'Resolution', 200);
disp([string(lab') compose('%.4f', kappa') compose('%.2f', sr)]);
fprintf('==FIG PAYOFF DONE==\n');
