function predlik_fullpost_sd()
% 2026-11-17: the S/D column of predlik_fullpost.m only, re-scored on the posterior normalized at each draw
% (ELBNSPHMC/output_sd_pt, W by Monte Carlo over 1,000 fixed shock paths; 16,000 draws from four chains).
% Rewrites s66final/draws_sd66_full.csv (old file kept as draws_sd66_full_sdpm_backup.csv) and scores it alone under
% tag sw236full66sdpt, with the same estimator, sample and subsets as predlik_fullpost.m. The sd rows of
% predlik_sw236full66_{score,long}.csv are then replaced by merge_sd_scores.m.
here = fileparts(mfilename('fullpath')); S = fullfile(here, 's66final');
J = fullfile(here, '..', '..', '6_extended_elb', 'julia_hmc', 'ELBNSPHMC');
old = fullfile(S, 'draws_sd66_full.csv');
if ~isfile(fullfile(S, 'draws_sd66_full_sdpm_backup.csv')), copyfile(old, fullfile(S, 'draws_sd66_full_sdpm_backup.csv')); end
fs = dir(fullfile(J, 'output_sd_pt', 'draws_seed*.csv')); T = table();
for f = 1:numel(fs)
    t = readtable(fullfile(fs(f).folder, fs(f).name), 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    T = [T; t(:, 1:36)]; %#ok<AGROW>
end
T.Properties.VariableNames = regexprep(T.Properties.VariableNames, '^z_', '');
writetable(T, old);
fprintf('[fullpost-sd] %d draws from %d chains, mean cprobp %.4f\n', height(T), numel(fs), mean(T.cprobp));
man = fullfile(S, 'manifest_predlik_sw_full66_sdpt.csv'); fm = fopen(man, 'w'); fprintf(fm, 'column,kind,path\n');
fprintf(fm, 'sd,draws,%s\n', old); fclose(fm);
predlik_wcc(man, 'sw236full66sdpt', 236, {'all7', {'dy','dc','dinve','labobs','pinfobs','dw','robs'}; ...
    'pinf', {'pinfobs'}; 'labobs', {'labobs'}; 'six_noh', {'dy','dc','dinve','pinfobs','dw','robs'}});
disp('==PREDLIK SD DONE==')
end
