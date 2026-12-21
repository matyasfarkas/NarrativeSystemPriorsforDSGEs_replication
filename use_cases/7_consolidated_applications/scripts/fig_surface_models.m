function fig_surface_models()
% 2026-12-21: figure of the identification subsection (fig:surface). Background: the Updated log posterior (likelihood +
% SW07 prior, 1966-2025) on the plane through the Updated mode, the second mode and the E+I posterior mean
% (6_extended_elb/surface_nsp.jl -> surface_nsp.csv), relative to its maximum and drawn against the Phillips-curve slope
% kappa and the sacrifice ratio SR12 of each point (one to one on the region shown: surface_onetoone_check.m). Markers:
% every column of Table 2 at its posterior-mean kappa and posterior-median SR12, the inputs of fig_payoff.m (kappa copied
% from Table 2; SR from output/sw/sacrifice_ratio_v3_summary.csv and sacrifice_ratio_ai_summary.csv). The columns'
% posteriors lie off the plane; they are placed by the two statistics only. The narrative columns of surface_nsp.csv
% (irf, elb, ei, sd) are not drawn.
% Colours: one blue ramp in nine bands down to -100; markers by family (benchmark ink, Okabe-Ito green and vermillion).
% Output: Figures/fig_surface_nsp.pdf in the paper repository; output/sw/fig_surface_nsp.{pdf,png}.
S = fileparts(mfilename('fullpath')); U = fullfile(S, '..', '..'); out = fullfile(S, '..', 'output', 'sw');
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); paper = NSP_.FIG_DIR;
% --- surface
T = readtable(fullfile(U, '6_extended_elb', 'surface_nsp.csv'));
s = unique(T.s); t = unique(T.t); G = @(v) reshape(v, numel(t), numel(s));
post = G(T.ll) + G(T.lp); K = G(T.kappa); R = G(T.sr12);
Z = post - max(post(:), [], 'omitnan'); Z(Z < -100) = NaN;                                  % the grid reaches -805; below -100 left blank
M2 = readtable(fullfile(U, '1_irf_matching', 'twomode', 'twomode66_points.csv'), 'TextType', 'string');
mA = M2(M2.point == "mode_from_upd66_mode", :); mB = M2(M2.point == "mode_from_second_mode_orig", :);
% --- Table 2 columns
lab   = {'Published', 'Updated', 'IRF', 'HF', 'VIX', 'r^*', 'ELB', 'E+I', 'S/D', 'AI-G', 'AI-V'};
key   = {'publ', 'upd', 'irf', 'hf', 'vix_is', 'rstar', 'elb25', 'ei25', 'sd_exact', 'ai_gfc', 'upd'};   % AI-V has the Updated posterior
kappa = [0.0283 0.0115 0.0039 0.0099 0.0073 0.0286 0.0054 0.0239 0.0152 0.0112 0.0115];
grp   = [0 0 1 2 2 2 2 2 2 2 2];            % 0 benchmark, 1 parameter-dependent, 2 shock-dependent
Q = readtable(fullfile(out, 'sacrifice_ratio_v3_summary.csv'), 'TextType', 'string');
Qa = readtable(fullfile(out, 'sacrifice_ratio_ai_summary.csv'), 'TextType', 'string');
Q = [Q(:, {'column', 'sr12_med'}); Qa(:, {'column', 'sr12_med'})];
sr = arrayfun(@(i) Q.sr12_med(Q.column == key{i}), 1:numel(key));
% --- colours
hx = @(h) sscanf(h(2:end), '%2x%2x%2x')' / 255;
ink = hx('#0b0b0b'); ink2 = hx('#52514e');
lev = [-100 -80 -60 -40 -30 -20 -10 -5 -2 0]; nb = numel(lev) - 1;     % band edges
anc = cell2mat(cellfun(hx, {'#edf4fd', '#9ec5f4', '#2a78d6', '#0f3570'}, 'UniformOutput', false)');
ramp = interp1([0 0.35 0.7 1], anc, linspace(0, 1, nb));          % one blue hue, light = low
fam = [ink; hx('#009e73'); hx('#d55e00')];          % Okabe-Ito green and vermillion: clear of the blue surface

f = figure('Units', 'centimeters', 'Position', [2 2 15 11.5], 'Color', 'w', 'Visible', 'off');
ax = axes(f, 'Position', [0.10 0.11 0.86 0.71]); hold(ax, 'on');
Zg = interp1(lev, 0:nb, Z);
surf(ax, K, R, Zg - 10, Zg, 'EdgeColor', 'none', 'FaceColor', 'interp');
colormap(ax, ramp); clim(ax, [0 nb]);
contour3(ax, K, R, Zg - 9.9, 1:nb-1, 'Color', 'w', 'LineWidth', 0.6);
% the two local modes, then the columns (2 px white rings)
plot3(ax, [mA.kappa mB.kappa], [mA.sr12 mB.sr12], [2 2], 'p', 'MarkerSize', 12, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', ink, 'LineWidth', 0.8);
for i = [3:10 11 2 1]                           % AI-V under Updated (same point), benchmarks on top
    if i == 1
        plot3(ax, kappa(i), sr(i), 3, 'd', 'MarkerSize', 7, 'MarkerFaceColor', ink, 'MarkerEdgeColor', 'w', 'LineWidth', 1.2);
    elseif i == 11
        plot3(ax, kappa(i), sr(i), 3, 'o', 'MarkerSize', 12, 'MarkerFaceColor', fam(3, :), 'MarkerEdgeColor', 'w', 'LineWidth', 1.4);
    else
        plot3(ax, kappa(i), sr(i), 3, 'o', 'MarkerSize', 7.5, 'MarkerFaceColor', fam(grp(i) + 1, :), 'MarkerEdgeColor', 'w', 'LineWidth', 1.4);
    end
end
% direct labels in ink: {column, label anchor (kappa, SR), alignment, leader line}; slope rises to the right as in fig_payoff.m
tx = @(x, y, str, ha) text(ax, x, y, 4, str, 'FontSize', 8, 'Color', ink, 'HorizontalAlignment', ha, 'VerticalAlignment', 'middle');
pos = {1, [0.0283 1.47], 'center', false; 2, [0.0175 3.72], 'left', true; 3, [0.0034 9.83], 'right', false; ...
       4, [0.0082 2.75], 'right', true; 5, [0.0064 4.53], 'right', false; 6, [0.0252 4.41], 'right', false; ...
       7, [0.0061 6.73], 'left', false; 8, [0.0210 1.68], 'right', false; 9, [0.0200 2.45], 'left', true; 10, [0.0108 4.10], 'center', true; ...
       11, [0.0150 4.40], 'left', true};
for r = 1:size(pos, 1)
    i = pos{r, 1}; p = pos{r, 2};
    if pos{r, 4}, plot3(ax, [kappa(i) p(1)], [sr(i) p(2)], [3.5 3.5], '-', 'Color', ink2, 'LineWidth', 0.4); end
    tx(p(1), p(2), lab{i}, pos{r, 3});
end
tx(0.0150, 3.18, 'First mode', 'left');
tx(0.00285, 6.45, 'Second mode', 'right');
% recessive axes
set(ax, 'XScale', 'log', 'YScale', 'log', 'XDir', 'normal', 'Box', 'off', 'TickDir', 'out', 'TickLength', [0.008 0.008], ...
    'FontSize', 8, 'XColor', ink2, 'YColor', ink2, 'LineWidth', 0.5, 'XTick', [0.002 0.005 0.01 0.02 0.03], ...
    'XTickLabel', {'0.002', '0.005', '0.01', '0.02', '0.03'}, 'YTick', [1.5 2 3 5 8 12], 'Layer', 'top');
view(ax, 2); xlim(ax, [0.0012 0.036]); ylim(ax, [1.3 13]);
xlabel(ax, 'Slope of the Phillips curve, \kappa', 'Color', ink); ylabel(ax, 'Sacrifice ratio', 'Color', ink);
% legend in the empty lower right
h = [plot(ax, NaN, NaN, 'p', 'MarkerSize', 10, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', ink), ...
     plot(ax, NaN, NaN, 'd', 'MarkerSize', 6, 'MarkerFaceColor', ink, 'MarkerEdgeColor', 'w'), ...
     plot(ax, NaN, NaN, 'o', 'MarkerSize', 6.5, 'MarkerFaceColor', fam(1, :), 'MarkerEdgeColor', 'w'), ...
     plot(ax, NaN, NaN, 'o', 'MarkerSize', 6.5, 'MarkerFaceColor', fam(2, :), 'MarkerEdgeColor', 'w'), ...
     plot(ax, NaN, NaN, 'o', 'MarkerSize', 6.5, 'MarkerFaceColor', fam(3, :), 'MarkerEdgeColor', 'w')];
lg = legend(ax, h, {'Posterior modes, 1966-2025', 'Published (1966-2004)', 'No system prior', 'Parameter-dependent prior', 'Shock-dependent prior'}, ...
            'Location', 'southwest', 'Box', 'off', 'FontSize', 7.5, 'TextColor', ink); lg.ItemTokenSize = [10 10];
% thin horizontal colour key on top
cb = colorbar(ax, 'northoutside'); cb.Position = [0.10 0.885 0.48 0.022]; cb.Ticks = 0:nb; cb.TickLabels = string(lev);
cb.TickLength = 0; cb.Box = 'off'; cb.FontSize = 7; cb.Color = ink2;
annotation(f, 'textbox', [0.595 0.862 0.40 0.06], 'String', 'Updated log posterior, relative to its peak', ...
           'EdgeColor', 'none', 'FontSize', 7.5, 'Color', ink2, 'VerticalAlignment', 'middle');
exportgraphics(f, fullfile(paper, 'fig_surface_nsp.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(out, 'fig_surface_nsp.pdf'), 'ContentType', 'vector'); exportgraphics(f, fullfile(out, 'fig_surface_nsp.png'), 'Resolution', 220);
disp([string(lab') compose('%.4f', kappa') compose('%.2f', sr')]);
fprintf('==FIG SURFACE DONE==\n');
end
