function results = convert_canova_irfs()
%% CONVERT CANOVA-DIZIOLI-JAKAB-MEEKS (2026) HF IRFs TO SW07 QUARTERLY FORMAT
%
% Reads monthly proxy-BVAR IRFs identified with Bauer-Swanson HF-MP
% instruments, converts to quarterly frequency, and maps to SW07
% observables: dy (output growth), pinfobs (inflation), robs (interest rate).
%
% Source: "HF MP IRFs from Canova et al 2026.xlsx"
%   - Monthly BVAR(12) with conjugate prior
%   - Sample: 1973:1-2020m2, instrument: 1988m2-2020m2
%   - Variables: 2Y Treasury, FFR (shadow), GDP, Core PCE, EBP, Stocks
%   - Identification: Bauer-Swanson orthogonalized monetary surprise
%
% Conversion:
%   dy(Q)      = GDP_level(Q) - GDP_level(Q-1)     [quarterly growth, pp]
%   pinfobs(Q) = PCE_level(Q) - PCE_level(Q-1)     [quarterly inflation, pp]
%   robs(Q)    = FFR(Q) / 4                         [quarterly rate, pp]
%
% where quarterly values = average of 3 monthly values.

fprintf('=== Converting Canova et al. (2026) HF IRFs to SW07 format ===\n\n');

%% Read Excel data
script_dir = fileparts(mfilename('fullpath'));
% Updated IRFs (Canova-Dizioli-Jakab-Meeks, 2026 revised) live in step1's local
% folder. Sheet "2_Extended variables_FFR_inst" is the direct successor of the
% original single-sheet file "HF MP IRFs from Canova et al 2026.xlsx".
xlsx_file  = fullfile(script_dir, 'HF MP IRFs from Canova et al 2026 - Updated.xlsx');
sheet_name = '2_Extended variables_FFR_inst';
output_dir = fullfile(script_dir, '..', 'output');

if ~exist(xlsx_file, 'file')
    % Fall back to original file for backward compatibility
    xlsx_file  = fullfile(script_dir, '..', 'HF MP IRFs from Canova et al 2026.xlsx');
    sheet_name = 1;
end
if ~exist(xlsx_file, 'file')
    error('Excel file not found: %s', xlsx_file);
end

% Data starts at row 6 (after 4 header rows + 1 column-header row)
% Columns: A=Months, B:D=2YT(med,lo,hi), E:G=FFR(med,lo,hi),
%           H:J=GDP(med,lo,hi), K:M=PCE(med,lo,hi),
%           N:P=EBP(med,lo,hi), Q:S=Stocks(med,lo,hi)
data = readmatrix(xlsx_file, 'Sheet', sheet_name, 'Range', 'A6:S55');
n_months = size(data, 1);  % 50 months

fprintf('[1/4] Read %d monthly IRF observations\n', n_months);

% Column mapping (verified from Excel):
%   Col 1 = Months, then each variable has 3 cols: median, low, high
%   Cols 2-4:  2-Year Treasury
%   Cols 5-7:  Fed Funds Rate (shadow below ZLB)
%   Cols 8-10: GDP (interpolated to monthly)
%   Cols 11-13: Core PCE price level
%   Cols 14-16: Excess bond premium
%   Cols 17-19: Stock prices

% 2-Year Treasury (for reference)
tsy2_med = data(:, 2);  tsy2_lo = data(:, 3);  tsy2_hi = data(:, 4);
% FFR (annualized rate, percentage points)
ffr_med = data(:, 5);   ffr_lo = data(:, 6);   ffr_hi = data(:, 7);
% GDP (cumulative level response, percent)
gdp_med = data(:, 8);   gdp_lo = data(:, 9);   gdp_hi = data(:, 10);
% Core PCE price level (cumulative level response, percent)
pce_med = data(:, 11);  pce_lo = data(:, 12);  pce_hi = data(:, 13);
% EBP (for reference)
ebp_med = data(:, 14);  ebp_lo = data(:, 15);  ebp_hi = data(:, 16);
% Stock prices (for reference)
sp_med  = data(:, 17);  sp_lo  = data(:, 18);  sp_hi  = data(:, 19);

%% Convert monthly to quarterly (average of 3 months per quarter)
n_q = floor(n_months / 3);  % 16 complete quarters
fprintf('[2/4] Converting to %d quarterly observations\n', n_q);

% Preallocate quarterly level responses
ffr_q = struct('med', zeros(n_q,1), 'lo', zeros(n_q,1), 'hi', zeros(n_q,1));
gdp_q = struct('med', zeros(n_q,1), 'lo', zeros(n_q,1), 'hi', zeros(n_q,1));
pce_q = struct('med', zeros(n_q,1), 'lo', zeros(n_q,1), 'hi', zeros(n_q,1));
tsy2_q = struct('med', zeros(n_q,1), 'lo', zeros(n_q,1), 'hi', zeros(n_q,1));
ebp_q = struct('med', zeros(n_q,1), 'lo', zeros(n_q,1), 'hi', zeros(n_q,1));
sp_q  = struct('med', zeros(n_q,1), 'lo', zeros(n_q,1), 'hi', zeros(n_q,1));

for q = 1:n_q
    idx = (q-1)*3 + (1:3);  % months for this quarter

    ffr_q.med(q) = mean(ffr_med(idx));
    ffr_q.lo(q)  = mean(ffr_lo(idx));
    ffr_q.hi(q)  = mean(ffr_hi(idx));

    gdp_q.med(q) = mean(gdp_med(idx));
    gdp_q.lo(q)  = mean(gdp_lo(idx));
    gdp_q.hi(q)  = mean(gdp_hi(idx));

    pce_q.med(q) = mean(pce_med(idx));
    pce_q.lo(q)  = mean(pce_lo(idx));
    pce_q.hi(q)  = mean(pce_hi(idx));

    tsy2_q.med(q) = mean(tsy2_med(idx));
    tsy2_q.lo(q)  = mean(tsy2_lo(idx));
    tsy2_q.hi(q)  = mean(tsy2_hi(idx));

    ebp_q.med(q) = mean(ebp_med(idx));
    ebp_q.lo(q)  = mean(ebp_lo(idx));
    ebp_q.hi(q)  = mean(ebp_hi(idx));

    sp_q.med(q) = mean(sp_med(idx));
    sp_q.lo(q)  = mean(sp_lo(idx));
    sp_q.hi(q)  = mean(sp_hi(idx));
end

%% Convert to SW07 observable units
fprintf('[3/4] Converting to SW07 observable units\n');

% --- y: quarterly output level (pp, cumulative response) ---
% Canova et al. GDP IRF is the output LEVEL response (not growth)
% Keep as-is: no first-differencing
y_med = gdp_q.med;
y_lo  = gdp_q.lo;
y_hi  = gdp_q.hi;

% --- pinfobs: quarterly inflation (pp) ---
% pinfobs(Q) = PCE_level(Q) - PCE_level(Q-1), PCE_level(0) = 0
pinf_med = [pce_q.med(1); diff(pce_q.med)];
pinf_lo  = [pce_q.lo(1);  diff(pce_q.lo)];
pinf_hi  = [pce_q.hi(1);  diff(pce_q.hi)];

% --- robs: quarterly interest rate (pp) ---
% robs = annualized FFR / 4
robs_med = ffr_q.med / 4;
robs_lo  = ffr_q.lo  / 4;
robs_hi  = ffr_q.hi  / 4;

%% Pack into format compatible with prior_restrictions
% irf_var_mean: [3 x H] where rows = {dy, pinfobs, robs}, cols = horizons
% irf_var_std:  [3 x H] uncertainty (from 68% bands)
H = n_q;
var_names = {'y', 'pinfobs', 'robs'};

irf_hf_mean = [y_med'; pinf_med'; robs_med'];
irf_hf_q16  = [y_lo';  pinf_lo';  robs_lo'];
irf_hf_q84  = [y_hi';  pinf_hi';  robs_hi'];

% Standard deviation from 68% bands: sigma ~ (q84 - q16) / 2
irf_hf_std = (irf_hf_q84 - irf_hf_q16) / 2;

% Also store all 6 variables for reference / extended matching
all_var_names = {'2Y_Treasury', 'FFR', 'GDP_level', 'CorePCE_level', 'EBP', 'StockPrices'};
irf_all_q_med = [tsy2_q.med'; ffr_q.med'; gdp_q.med'; pce_q.med'; ebp_q.med'; sp_q.med'];
irf_all_q_lo  = [tsy2_q.lo';  ffr_q.lo';  gdp_q.lo';  pce_q.lo';  ebp_q.lo';  sp_q.lo'];
irf_all_q_hi  = [tsy2_q.hi';  ffr_q.hi';  gdp_q.hi';  pce_q.hi';  ebp_q.hi';  sp_q.hi'];

%% Normalize to 100bp annualized FFR shock (standard in CTW literature)
% Scale factor: 1.0 / FFR_impact_annualized (so FFR impact becomes 1.0 ann. pp)
% Then robs impact = 0.25 quarterly pp (= 100bp/4)
ffr_impact_ann = ffr_q.med(1);  % annualized FFR impact at Q0
scale_100bp = 1.0 / ffr_impact_ann;
fprintf('      Normalization scale: %.4f (FFR impact Q0 = %.4f ann. pp)\n', ...
    scale_100bp, ffr_impact_ann);

irf_norm_mean = irf_hf_mean * scale_100bp;
irf_norm_std  = abs(irf_hf_std) * scale_100bp;
irf_norm_q16  = irf_hf_q16 * scale_100bp;
irf_norm_q84  = irf_hf_q84 * scale_100bp;

%% For IRF matching: use normalized version (compatible with prior_restrictions)
% The prior_restrictions file loads: irf_var_mean, irf_var_std, H
% Both DSGE and target are normalized to unit robs impact.
irf_var_mean = irf_norm_mean;
irf_var_std  = irf_norm_std;
irf_var_q16  = irf_norm_q16;
irf_var_q84  = irf_norm_q84;
p = 0;  % not from a VAR lag structure
n_accept = 1;  % proxy-BVAR posterior draws (not bootstrap)
source = 'Canova-Dizioli-Jakab-Meeks (2026), Bauer-Swanson HF-MP instrument';
normalization = '100bp annualized FFR shock';

%% Save
fprintf('[4/4] Saving results\n');

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

% Save HF IRFs (normalized + raw + all variables)
save(fullfile(output_dir, 'hf_irfs.mat'), ...
    'irf_var_mean', 'irf_var_std', 'irf_var_q16', 'irf_var_q84', ...
    'irf_hf_mean', 'irf_hf_std', 'irf_hf_q16', 'irf_hf_q84', ...
    'irf_norm_mean', 'irf_norm_std', 'irf_norm_q16', 'irf_norm_q84', ...
    'irf_all_q_med', 'irf_all_q_lo', 'irf_all_q_hi', ...
    'var_names', 'all_var_names', 'H', 'p', 'n_accept', 'source', ...
    'normalization', 'scale_100bp', 'ffr_impact_ann', ...
    'gdp_q', 'pce_q', 'ffr_q', 'tsy2_q', 'ebp_q', 'sp_q');
fprintf('      Saved: hf_irfs.mat\n');

%% Display conversion summary
fprintf('\n=== SW07 Observable IRFs (Canova et al. 2026, HF-MP identified) ===\n\n');
fprintf('Normalization: 1-unit Bauer-Swanson orthogonalized monetary surprise\n');
fprintf('FFR impact (Q0 quarterly avg): %.3f annualized pp = %.4f quarterly pp\n', ...
    ffr_q.med(1), robs_med(1));
fprintf('\n');

fprintf('%-6s  %-12s  %-12s  %-12s\n', 'Q', 'dy (pp)', 'pinfobs (pp)', 'robs (pp q)');
fprintf('%-6s  %-12s  %-12s  %-12s\n', '---', '--------', '-----------', '----------');
for q = 1:min(n_q, 16)
    fprintf('Q=%-4d  %+8.4f     %+8.4f      %+8.4f\n', ...
        q-1, irf_var_mean(1,q), irf_var_mean(2,q), irf_var_mean(3,q));
end
fprintf('\n');

fprintf('Uncertainty (std from 68%% bands):\n');
fprintf('%-6s  %-12s  %-12s  %-12s\n', 'Q', 'dy', 'pinfobs', 'robs');
for q = 1:min(4, n_q)
    fprintf('Q=%-4d  %8.4f     %8.4f      %8.4f\n', ...
        q-1, irf_var_std(1,q), irf_var_std(2,q), irf_var_std(3,q));
end
fprintf('  ...\n');

fprintf('\nDone. Use hf_irfs.mat as target for IRF-matching system prior.\n');
fprintf('In prior_restrictions: load hf_irfs.mat instead of var_irfs.mat\n\n');

%% Plot: Canova et al. HF IRFs in SW07 format (normalized to 100bp)
plot_hf_irfs(irf_norm_mean, irf_norm_q16, irf_norm_q84, ...
    irf_all_q_med, irf_all_q_lo, irf_all_q_hi, ...
    scale_100bp, n_q, output_dir);

if nargout > 0
    results = struct('irf_var_mean', irf_var_mean, 'irf_var_std', irf_var_std, ...
        'irf_var_q16', irf_var_q16, 'irf_var_q84', irf_var_q84, ...
        'H', H, 'var_names', {var_names}, 'source', source);
end

end


function plot_hf_irfs(irf_norm, irf_norm_lo, irf_norm_hi, ...
    irf_all_med, irf_all_lo, irf_all_hi, scale, n_q, output_dir)
% Plot all 6 variables and SW07-mapped observables

horizon = 0:(n_q-1);

% --- Figure 1: SW07 observables (dy, pinfobs, robs) ---
fig1 = figure('Name', 'HF-MP IRFs: SW07 Observables', ...
    'Color', 'white', 'Units', 'inches', ...
    'Position', [0.25 0.25 10.5 3.6], ...
    'PaperUnits', 'inches', 'PaperSize', [10.5 3.6], ...
    'PaperPosition', [0 0 10.5 3.6], 'Visible', 'off');

tiled = tiledlayout(fig1, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Row order for display: [robs, dy, pinfobs] = rows [3, 1, 2] of irf_norm
display_order = [3, 1, 2];
panel_titles = {'Federal Funds Rate', 'Output', 'Inflation'};
y_labels = {'pp (quarterly)', 'pp', 'pp'};

blue = [0.12 0.33 0.68];
blue_light = [0.82 0.88 0.97];

for idx = 1:3
    ax = nexttile(tiled, idx);
    hold(ax, 'on');

    r = display_order(idx);
    fill(ax, [horizon fliplr(horizon)], ...
        [irf_norm_lo(r,:) fliplr(irf_norm_hi(r,:))], ...
        blue_light, 'EdgeColor', 'none', 'FaceAlpha', 0.75);
    plot(ax, horizon, irf_norm(r,:), '-', 'Color', blue, 'LineWidth', 1.8);
    plot(ax, [0 n_q-1], [0 0], ':', 'Color', [0.55 0.55 0.55], ...
        'LineWidth', 0.7, 'HandleVisibility', 'off');

    title(ax, panel_titles{idx}, 'FontSize', 10, 'FontWeight', 'bold');
    xlim(ax, [0 n_q-1]);
    xticks(ax, 0:4:n_q);
    xlabel(ax, 'Quarters', 'FontSize', 9);
    if idx == 1
        ylabel(ax, 'Response to 100bp FFR shock', 'FontSize', 9);
    end
    box(ax, 'on'); grid(ax, 'on');
    ax.GridAlpha = 0.12; ax.LineWidth = 0.6; ax.FontSize = 8; ax.TickDir = 'out';
end

title(tiled, 'Canova-Dizioli-Jakab-Meeks (2026): HF-Identified MP Shock', ...
    'FontSize', 11, 'FontWeight', 'bold');

exportgraphics(fig1, fullfile(output_dir, 'hf_irf_sw07_obs.png'), 'Resolution', 300);
exportgraphics(fig1, fullfile(output_dir, 'hf_irf_sw07_obs.pdf'), 'ContentType', 'vector');
close(fig1);
fprintf('      Saved: hf_irf_sw07_obs.png/pdf\n');

% --- Figure 2: All 6 variables (raw, unscaled) ---
fig2 = figure('Name', 'HF-MP IRFs: All Variables', ...
    'Color', 'white', 'Units', 'inches', ...
    'Position', [0.25 0.25 12 7.5], ...
    'PaperUnits', 'inches', 'PaperSize', [12 7.5], ...
    'PaperPosition', [0 0 12 7.5], 'Visible', 'off');

tiled2 = tiledlayout(fig2, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

all_titles = {'2-Year Treasury', 'Federal Funds Rate', 'GDP (level)', ...
              'Core PCE (level)', 'Excess Bond Premium', 'Stock Prices'};
all_units = {'pp (ann.)', 'pp (ann.)', '%', '%', 'pp', 'index points'};

for idx = 1:6
    ax = nexttile(tiled2, idx);
    hold(ax, 'on');

    fill(ax, [horizon fliplr(horizon)], ...
        [irf_all_lo(idx,:) fliplr(irf_all_hi(idx,:))], ...
        blue_light, 'EdgeColor', 'none', 'FaceAlpha', 0.75);
    plot(ax, horizon, irf_all_med(idx,:), '-', 'Color', blue, 'LineWidth', 1.5);
    plot(ax, [0 n_q-1], [0 0], ':', 'Color', [0.55 0.55 0.55], ...
        'LineWidth', 0.7, 'HandleVisibility', 'off');

    title(ax, all_titles{idx}, 'FontSize', 10, 'FontWeight', 'bold');
    ylabel(ax, all_units{idx}, 'FontSize', 8);
    xlim(ax, [0 n_q-1]);
    xticks(ax, 0:4:n_q);
    xlabel(ax, 'Quarters', 'FontSize', 8);
    box(ax, 'on'); grid(ax, 'on');
    ax.GridAlpha = 0.12; ax.LineWidth = 0.6; ax.FontSize = 8; ax.TickDir = 'out';
end

title(tiled2, 'Canova et al. (2026): HF-Identified MP Shock — All Variables', ...
    'FontSize', 11, 'FontWeight', 'bold');

exportgraphics(fig2, fullfile(output_dir, 'hf_irf_all_vars.png'), 'Resolution', 300);
exportgraphics(fig2, fullfile(output_dir, 'hf_irf_all_vars.pdf'), 'ContentType', 'vector');
close(fig2);
fprintf('      Saved: hf_irf_all_vars.png/pdf\n');

end
