%% Plot Prior-Implied IRFs: Motivation Figure for Section 4.1
% Generates fan chart of monetary policy IRFs under the SW07 prior.
% Run after: dynare sw07_prior_irf_analysis

script_dir = fileparts(mfilename('fullpath'));
output_dir = fullfile(script_dir, '..', 'output');
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); figures_dir = NSP_.FIG_DIR;

%% 1. Extract results
results = oo_.prior_function_results;
N = size(results, 1);

% Stack into 3D array, identify valid draws
H_full = 20;  % callback computes 20 quarters
H = 16;       % truncate to Canova et al. horizon
irf_all = NaN(3, H_full, N);
valid = false(N, 1);
for i = 1:N
    irf_i = results{i, 1};
    if ~isscalar(irf_i) && ~any(isnan(irf_i(:)))
        irf_all(:, :, i) = irf_i;
        valid(i) = true;
    end
end
irf_valid = irf_all(:, 1:H, valid);  % truncate to H quarters
N_valid = sum(valid);
fprintf('Valid draws: %d / %d (%.0f%% BK failures)\n', N_valid, N, 100*(1-N_valid/N));

%% 2. Compute percentiles
pcts = [5, 16, 50, 84, 95];
irf_pct = zeros(3, H, length(pcts));
for v = 1:3
    for h = 1:H
        irf_pct(v, h, :) = prctile(squeeze(irf_valid(v, h, :)), pcts);
    end
end

%% 3. Plot
fig = figure('Name', 'Prior-Implied MP Transmission', ...
    'Color', 'white', 'Units', 'inches', ...
    'Position', [0.25 0.25 10.5 3.6], ...
    'PaperUnits', 'inches', 'PaperSize', [10.5 3.6], ...
    'PaperPosition', [0 0 10.5 3.6], 'Visible', 'off');

tiled = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

panel_titles = {'Federal Funds Rate', 'Output', 'Inflation'};
display_order = [3, 1, 2];  % robs, y, pinfobs
horizon = 0:(H-1);

col_light = [0.85 0.85 0.85];
col_med   = [0.65 0.65 0.65];
col_line  = [0.15 0.15 0.15];
col_zero  = [0.55 0.55 0.55];

for idx = 1:3
    ax = nexttile(tiled, idx);
    hold(ax, 'on');

    v = display_order(idx);

    % 5-95 band
    q5  = squeeze(irf_pct(v, :, 1));
    q95 = squeeze(irf_pct(v, :, 5));
    fill(ax, [horizon fliplr(horizon)], [q5 fliplr(q95)], ...
        col_light, 'EdgeColor', 'none', 'FaceAlpha', 0.8);

    % 16-84 band
    q16 = squeeze(irf_pct(v, :, 2));
    q84 = squeeze(irf_pct(v, :, 4));
    fill(ax, [horizon fliplr(horizon)], [q16 fliplr(q84)], ...
        col_med, 'EdgeColor', 'none', 'FaceAlpha', 0.8);

    % Median
    q50 = squeeze(irf_pct(v, :, 3));
    plot(ax, horizon, q50, '--', 'Color', col_line, 'LineWidth', 1.4);

    % Zero line
    plot(ax, [0 H-1], [0 0], ':', 'Color', col_zero, 'LineWidth', 0.7, ...
        'HandleVisibility', 'off');

    title(ax, panel_titles{idx}, 'FontSize', 10, 'FontWeight', 'bold');
    xlim(ax, [0 H-1]);
    xticks(ax, 0:4:20);
    xlabel(ax, 'Quarters', 'FontSize', 9);
    if idx == 1
        ylabel(ax, 'Response to 100bp FFR shock', 'FontSize', 9);
    end
    box(ax, 'on'); grid(ax, 'on');
    ax.GridAlpha = 0.12; ax.LineWidth = 0.6; ax.FontSize = 8; ax.TickDir = 'out';
end

% Legend
lg = legend({'90% prior band', '68% prior band', 'Prior median'}, ...
    'Orientation', 'horizontal', 'NumColumns', 3, 'FontSize', 7.5);
lg.Layout.Tile = 'south';

%% 4. Save
if ~exist(output_dir, 'dir'), mkdir(output_dir); end
exportgraphics(fig, fullfile(output_dir, 'prior_irfs_motivation.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(output_dir, 'prior_irfs_motivation.png'), 'Resolution', 300);
close(fig);
fprintf('Saved: prior_irfs_motivation.pdf/png\n');

% Copy to LaTeX Figures
if exist(figures_dir, 'dir')
    copyfile(fullfile(output_dir, 'prior_irfs_motivation.pdf'), figures_dir);
    fprintf('Copied to: %s\n', figures_dir);
end
