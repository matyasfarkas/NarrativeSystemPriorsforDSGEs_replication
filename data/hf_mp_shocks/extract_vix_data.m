function extract_vix_data()
% EXTRACT_VIX_DATA Extract and process quarterly VIX for HF-MP NSP
%
% This script:
%   1. Loads monthly VIX from FRED (or local CSV)
%   2. Converts to quarterly frequency (end-of-quarter average)
%   3. Aligns with HF-MP shock dates (1988Q1-2024Q4)
%   4. Normalizes by sample mean
%   5. Saves to quarterly_vix.mat
%
% VIX Data Source:
%   - FRED series: VIXCLS
%   - URL: https://fred.stlouisfed.org/series/VIXCLS
%   - Availability: 1990-01-02 to present (VIX introduced Jan 1990)
%
% Output:
%   quarterly_vix.mat containing:
%     - quarterly_vix: Raw quarterly VIX values
%     - quarterly_vix_normalized: VIX / mean(VIX)
%     - vix_dates: Datetime array of quarters
%     - vix_mean: Sample mean of VIX
%     - vix_std: Sample standard deviation
%
% Notes:
%   - HF-MP shocks run from 1988Q1-2024Q4
%   - VIX only available from 1990Q1 onwards
%   - For main analysis, restrict sample to 1990Q1+ where VIX available
%   - Alternative: Could impute pre-1990 using S&P 500 realized volatility
%
% Copyright 2026 Z. Jakab and M. Farkas

fprintf('\n========================================\n');
fprintf('  VIX DATA EXTRACTION FOR HF-MP NSP\n');
fprintf('========================================\n\n');

%% Step 1: Load monthly VIX data

% Check if VIX CSV exists locally
vix_file = 'VIXCLS.csv';
if ~exist(vix_file, 'file')
    error(['VIX data file not found: %s\n\n' ...
           'Please download from FRED:\n' ...
           '  1. Go to: https://fred.stlouisfed.org/series/VIXCLS\n' ...
           '  2. Click "Download" → Select CSV format\n' ...
           '  3. Save as "%s" in this directory\n' ...
           '  4. Re-run this script\n'], vix_file, vix_file);
end

fprintf('Step 1: Loading monthly VIX from %s...\n', vix_file);

% Read VIX CSV
vix_table = readtable(vix_file);

% Extract date and VIX columns
% Expected format: DATE, VIXCLS
if ~ismember('DATE', vix_table.Properties.VariableNames)
    error('VIX CSV must have "DATE" column. Check file format.');
end
if ~ismember('VIXCLS', vix_table.Properties.VariableNames)
    error('VIX CSV must have "VIXCLS" column. Check file format.');
end

vix_dates_monthly = datetime(vix_table.DATE, 'InputFormat', 'yyyy-MM-dd');
vix_values_monthly = vix_table.VIXCLS;

% Remove any missing values
valid_idx = ~isnan(vix_values_monthly);
vix_dates_monthly = vix_dates_monthly(valid_idx);
vix_values_monthly = vix_values_monthly(valid_idx);

fprintf('  Loaded %d monthly observations from %s to %s\n', ...
    length(vix_values_monthly), ...
    datestr(vix_dates_monthly(1), 'yyyy-mm'), ...
    datestr(vix_dates_monthly(end), 'yyyy-mm'));

%% Step 2: Convert to quarterly frequency

fprintf('\nStep 2: Converting to quarterly frequency...\n');

% Assign each month to its quarter
quarters_monthly = dateshift(vix_dates_monthly, 'end', 'quarter');

% Get unique quarters
[unique_quarters, ~, quarter_idx] = unique(quarters_monthly);

% Compute quarterly average (mean of months in each quarter)
vix_quarterly = accumarray(quarter_idx, vix_values_monthly, [], @mean);

fprintf('  Created %d quarterly observations from %s to %s\n', ...
    length(vix_quarterly), ...
    datestr(unique_quarters(1), 'yyyy-QQ'), ...
    datestr(unique_quarters(end), 'yyyy-QQ'));

%% Step 3: Align with HF-MP shock dates

fprintf('\nStep 3: Aligning with HF-MP shock dates...\n');

% Load HF-MP shock dates
load('mpshocks.mat', 'tt');
hf_dates = tt.Properties.RowTimes;

fprintf('  HF-MP shocks: %d quarters from %s to %s\n', ...
    length(hf_dates), ...
    datestr(hf_dates(1), 'yyyy-QQ'), ...
    datestr(hf_dates(end), 'yyyy-QQ'));

% Find intersection of VIX and HF-MP dates
[aligned_dates, ia_hf, ia_vix] = intersect(hf_dates, unique_quarters);

fprintf('  Aligned sample: %d quarters from %s to %s\n', ...
    length(aligned_dates), ...
    datestr(aligned_dates(1), 'yyyy-QQ'), ...
    datestr(aligned_dates(end), 'yyyy-QQ'));

% Extract aligned VIX values
vix_aligned = vix_quarterly(ia_vix);
vix_dates = aligned_dates;

% Report any missing periods
if length(aligned_dates) < length(hf_dates)
    missing_start = hf_dates(1);
    missing_end = aligned_dates(1) - calquarters(1);
    fprintf('\n  WARNING: VIX not available for %s to %s\n', ...
        datestr(missing_start, 'yyyy-QQ'), ...
        datestr(missing_end, 'yyyy-QQ'));
    fprintf('  Main analysis will use %s onwards\n', ...
        datestr(aligned_dates(1), 'yyyy-QQ'));
end

%% Step 4: Normalize VIX

fprintf('\nStep 4: Computing normalized VIX...\n');

vix_mean = mean(vix_aligned);
vix_std = std(vix_aligned);
vix_normalized = vix_aligned / vix_mean;

fprintf('  VIX statistics:\n');
fprintf('    Mean:   %.2f\n', vix_mean);
fprintf('    Std:    %.2f\n', vix_std);
fprintf('    Min:    %.2f (Quarter: %s)\n', min(vix_aligned), ...
    datestr(vix_dates(vix_aligned == min(vix_aligned)), 'yyyy-QQ'));
fprintf('    Max:    %.2f (Quarter: %s)\n', max(vix_aligned), ...
    datestr(vix_dates(vix_aligned == max(vix_aligned)), 'yyyy-QQ'));

%% Step 5: Save results

fprintf('\nStep 5: Saving to quarterly_vix.mat...\n');

quarterly_vix = vix_aligned;
quarterly_vix_normalized = vix_normalized;

save('quarterly_vix.mat', 'quarterly_vix', 'quarterly_vix_normalized', ...
     'vix_dates', 'vix_mean', 'vix_std');

fprintf('  Saved successfully!\n');

%% Step 6: Generate diagnostic plots

fprintf('\nStep 6: Generating diagnostic plots...\n');

figure('Name', 'VIX Data Diagnostics', 'Position', [100 100 1200 800]);

% Panel 1: VIX time series
subplot(3,1,1);
plot(vix_dates, quarterly_vix, 'b-', 'LineWidth', 1.5);
hold on;
yline(vix_mean, 'r--', 'LineWidth', 1.5, 'Label', sprintf('Mean = %.1f', vix_mean));
yline(vix_mean + vix_std, 'r:', 'LineWidth', 1, 'Label', '+1 SD');
yline(vix_mean - vix_std, 'r:', 'LineWidth', 1, 'Label', '-1 SD');
title('Quarterly VIX (End-of-Quarter Average)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('VIX Level');
xlabel('Quarter');
grid on;
xlim([vix_dates(1) vix_dates(end)]);

% Shade high VIX periods (> mean + 1 SD)
high_vix = quarterly_vix > (vix_mean + vix_std);
if any(high_vix)
    yl = ylim;
    for i = find(high_vix)'
        fill([vix_dates(i)-calquarters(0.5), vix_dates(i)+calquarters(0.5), ...
              vix_dates(i)+calquarters(0.5), vix_dates(i)-calquarters(0.5)], ...
             [yl(1) yl(1) yl(2) yl(2)], 'r', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
    end
end

% Panel 2: Normalized VIX
subplot(3,1,2);
plot(vix_dates, vix_normalized, 'g-', 'LineWidth', 1.5);
hold on;
yline(1, 'k--', 'LineWidth', 1.5, 'Label', 'Mean = 1.0');
title('Normalized VIX (VIX_t / mean(VIX))', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Normalized VIX');
xlabel('Quarter');
grid on;
xlim([vix_dates(1) vix_dates(end)]);

% Panel 3: Histogram
subplot(3,1,3);
histogram(vix_normalized, 30, 'FaceColor', 'b', 'EdgeColor', 'k', 'FaceAlpha', 0.7);
hold on;
xline(1, 'r--', 'LineWidth', 2, 'Label', 'Mean = 1.0');
title('Distribution of Normalized VIX', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('VIX_t / mean(VIX)');
ylabel('Frequency');
grid on;

% Save figure
saveas(gcf, 'vix_diagnostics.pdf');
fprintf('  Diagnostic plot saved to vix_diagnostics.pdf\n');

%% Summary

fprintf('\n========================================\n');
fprintf('  VIX DATA EXTRACTION COMPLETE\n');
fprintf('========================================\n\n');

fprintf('Summary:\n');
fprintf('  - Quarterly VIX: %d observations\n', length(quarterly_vix));
fprintf('  - Sample period: %s to %s\n', ...
    datestr(vix_dates(1), 'yyyy-QQ'), ...
    datestr(vix_dates(end), 'yyyy-QQ'));
fprintf('  - Mean VIX: %.2f\n', vix_mean);
fprintf('  - Output file: quarterly_vix.mat\n');
fprintf('  - Diagnostic plot: vix_diagnostics.pdf\n\n');

fprintf('Next steps:\n');
fprintf('  1. Review vix_diagnostics.pdf to verify data quality\n');
fprintf('  2. Check alignment with HF-MP shock dates\n');
fprintf('  3. Proceed to implement time-varying variance functions\n\n');

end
