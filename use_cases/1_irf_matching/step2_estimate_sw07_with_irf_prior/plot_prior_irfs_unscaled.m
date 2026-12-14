%% plot_prior_irfs_unscaled.m
% Two-panel comparison of SW07 prior-predictive MP IRFs:
%   Top row: NORMALIZED to a 100bp annualized FFR shock (current convention)
%   Bottom row: UNSCALED — raw response to a one-standard-deviation MP shock
%
% Loads results from sw07_prior_irf_analysis (rows 1-3 scaled, rows 4-6 unscaled).
% Saves: prior_irfs_scaled_vs_unscaled.{pdf,png} in LaTeX Draft/Figures.

clear; close all;

script_dir = fileparts(mfilename('fullpath'));
prior_res_file = fullfile(script_dir, 'sw07_prior_irf_analysis', 'Output', ...
    'sw07_prior_irf_analysis_results.mat');
fprintf('Loading %s\n', prior_res_file);

prior_res = load(prior_res_file, 'oo_');
results = prior_res.oo_.prior_function_results;
N_prior = size(results, 1);

H = 20;
H_plot = 16;

% Collect scaled (rows 1-3) and unscaled (rows 4-6) IRFs
scaled.y    = NaN(N_prior, H);
scaled.pinf = NaN(N_prior, H);
scaled.robs = NaN(N_prior, H);
unsc.y      = NaN(N_prior, H);
unsc.pinf   = NaN(N_prior, H);
unsc.robs   = NaN(N_prior, H);
n_valid = 0;
for i = 1:N_prior
    irf_i = results{i, 1};
    if ~isscalar(irf_i) && size(irf_i,1) >= 6 && ~any(isnan(irf_i(:)))
        n_valid = n_valid + 1;
        scaled.y(n_valid, :)    = irf_i(1, :);
        scaled.pinf(n_valid, :) = irf_i(2, :);
        scaled.robs(n_valid, :) = irf_i(3, :);
        unsc.y(n_valid, :)      = irf_i(4, :);
        unsc.pinf(n_valid, :)   = irf_i(5, :);
        unsc.robs(n_valid, :)   = irf_i(6, :);
    end
end
scaled.y    = scaled.y(1:n_valid, :);
scaled.pinf = scaled.pinf(1:n_valid, :);
scaled.robs = scaled.robs(1:n_valid, :);
unsc.y      = unsc.y(1:n_valid, :);
unsc.pinf   = unsc.pinf(1:n_valid, :);
unsc.robs   = unsc.robs(1:n_valid, :);
fprintf('Valid prior draws: %d / %d\n', n_valid, N_prior);

pcts = [5, 16, 50, 84, 95];
sc_pct = compute_pct(scaled, pcts, H);
un_pct = compute_pct(unsc, pcts, H);

%% Plot
hz = 0:(H_plot-1);
fig = figure('Color', 'white', 'Units', 'inches', ...
    'Position', [0.5 0.5 11 7], ...
    'PaperUnits', 'inches', 'PaperSize', [11 7], ...
    'PaperPosition', [0 0 11 7], 'Visible', 'off');
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

c_90 = [0.88 0.88 0.88]; c_68 = [0.68 0.68 0.68]; c_ln = [0.20 0.20 0.20];

panel_titles = {'Federal Funds Rate', 'Output', 'Inflation'};
vars = {'robs', 'y', 'pinf'};

% Row 1: scaled
for col = 1:3
    ax = nexttile(tl, col); hold(ax, 'on');
    plot_bands(ax, hz, sc_pct, vars{col}, c_90, c_68);
    plot(ax, hz, sc_pct.(vars{col})(3, 1:H_plot), '-', 'Color', c_ln, 'LineWidth', 1.6);
    plot(ax, [0 H_plot-1], [0 0], '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5);
    title(ax, panel_titles{col}, 'FontSize', 10, 'FontWeight', 'bold');
    xlim(ax, [0 H_plot-1]); xticks(ax, 0:4:H_plot);
    if col == 1, ylabel(ax, {'(a) Scaled to 100bp', 'annualized FFR shock'}, 'FontSize', 9); end
    box(ax, 'on'); grid(ax, 'on'); ax.GridAlpha = 0.12; ax.FontSize = 9; ax.TickDir = 'out';
end

% Row 2: unscaled
for col = 1:3
    ax = nexttile(tl, 3+col); hold(ax, 'on');
    plot_bands(ax, hz, un_pct, vars{col}, c_90, c_68);
    plot(ax, hz, un_pct.(vars{col})(3, 1:H_plot), '-', 'Color', c_ln, 'LineWidth', 1.6);
    plot(ax, [0 H_plot-1], [0 0], '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5);
    xlim(ax, [0 H_plot-1]); xticks(ax, 0:4:H_plot);
    xlabel(ax, 'Quarters', 'FontSize', 9);
    if col == 1, ylabel(ax, {'(b) Unscaled', 'one s.d. MP shock'}, 'FontSize', 9); end
    box(ax, 'on'); grid(ax, 'on'); ax.GridAlpha = 0.12; ax.FontSize = 9; ax.TickDir = 'out';
end

% Single legend on first panel
legend(nexttile(tl, 1), {'90% prior', '68% prior', 'Prior median'}, ...
    'FontSize', 7, 'Location', 'northeast', 'Box', 'off');

title(tl, {'Prior-Implied Monetary Policy Transmission: Scaled vs Unscaled', ...
    '\fontsize{8}\it Top row normalized to 100bp annualized FFR shock; bottom row to one-s.d. MP shock'}, ...
    'FontSize', 11, 'FontWeight', 'bold');

%% Save
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); out_dir = NSP_.FIG_DIR;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
out_pdf = fullfile(out_dir, 'prior_irfs_scaled_vs_unscaled.pdf');
out_png = fullfile(out_dir, 'prior_irfs_scaled_vs_unscaled.png');
exportgraphics(fig, out_pdf, 'ContentType', 'vector');
exportgraphics(fig, out_png, 'Resolution', 300);
close(fig);
fprintf('Saved: %s\n', out_pdf);

%% Report summary stats
fprintf('\nPrior-implied MP IRF at peak (median across draws):\n');
[~, idx_peak_sc] = max(abs(sc_pct.y(3,:)));
fprintf('  SCALED:   output peak %.3f pp at q=%d; FFR impact %.3f pp\n', ...
    sc_pct.y(3, idx_peak_sc), idx_peak_sc-1, sc_pct.robs(3,1));
[~, idx_peak_un] = max(abs(un_pct.y(3,:)));
fprintf('  UNSCALED: output peak %.3f pp at q=%d; FFR impact %.3f pp\n', ...
    un_pct.y(3, idx_peak_un), idx_peak_un-1, un_pct.robs(3,1));
fprintf('  Median FFR-impact across draws (unscaled): %.4f pp\n', un_pct.robs(3,1));

%% Local helpers
function out = compute_pct(bands, pcts, H)
    fields = {'y', 'pinf', 'robs'};
    for k = 1:length(fields)
        f = fields{k};
        out.(f) = zeros(length(pcts), H);
        for h = 1:H
            out.(f)(:, h) = prctile(bands.(f)(:, h), pcts);
        end
    end
end

function plot_bands(ax, hz, pct, varname, col_90, col_68)
    H_plot = length(hz);
    q5  = pct.(varname)(1, 1:H_plot); q95 = pct.(varname)(5, 1:H_plot);
    q16 = pct.(varname)(2, 1:H_plot); q84 = pct.(varname)(4, 1:H_plot);
    fill(ax, [hz fliplr(hz)], [q5 fliplr(q95)], col_90, 'EdgeColor', 'none', 'FaceAlpha', 0.7);
    fill(ax, [hz fliplr(hz)], [q16 fliplr(q84)], col_68, 'EdgeColor', 'none', 'FaceAlpha', 0.8);
end
