function predlik_fullpost()
% 2026-11-16: forecast scores of 2005Q1-2024Q4 under each column's FULL-SAMPLE posterior distribution (the draws behind
% the posterior means of Table nsp_applications: Published 1966-2004 original data, all others 1966-2025). WCC mc
% estimator: log of the average over draws of L(y*_{t+h}|Y_t; theta_s), VIX weighted by exp(logw). Not a pseudo
% out-of-sample test: the parameter draws use the data being forecast. ELB, E+I, S/D: the four Julia chains of
% ELBNSPHMC/output_{elb_full_ext,ei_full,sd_pm} (16,000 draws each, z_ prefix dropped) written to
% s66final/draws_<col>66_full.csv. Subsets all7, inflation, hours, six others. Tag sw236full66.
here = fileparts(mfilename('fullpath')); S = fullfile(here, 's66final');
J = fullfile(here, '..', '..', '6_extended_elb', 'julia_hmc', 'ELBNSPHMC');
jd = {'elb', 'output_elb_full_ext'; 'ei', 'output_ei_full'; 'sd', 'output_sd_pt'};
for j = 1:size(jd,1)
    fs = dir(fullfile(J, jd{j,2}, 'draws_seed*.csv')); T = table();
    for f = 1:numel(fs)
        t = readtable(fullfile(fs(f).folder, fs(f).name), 'Delimiter', ',', 'VariableNamingRule', 'preserve');
        T = [T; t(:, 1:36)]; %#ok<AGROW>
    end
    T.Properties.VariableNames = regexprep(T.Properties.VariableNames, '^z_', '');
    writetable(T, fullfile(S, sprintf('draws_%s66_full.csv', jd{j,1})));
    fprintf('[fullpost] %s: %d draws from %d chains, mean cprobp %.4f\n', jd{j,1}, height(T), numel(fs), mean(T.cprobp));
end
st = fullfile(S, 'p6_2026-10-30', 'stageC');
cols = {'publ', fullfile(st, 'draws_publ_10k.csv'); 'upd', fullfile(st, 'draws_upd66_10k.csv'); ...
        'irf', fullfile(st, 'draws_irf66_10k.csv'); 'hf', fullfile(st, 'draws_hf66_10k.csv'); ...
        'vix', fullfile(S, 'draws_vix66_is.csv'); 'rstar', fullfile(S, 'draws_rstar66_10k.csv'); ...
        'elb', fullfile(S, 'draws_elb66_full.csv'); 'ei', fullfile(S, 'draws_ei66_full.csv'); 'sd', fullfile(S, 'draws_sd66_full.csv')};
man = fullfile(S, 'manifest_predlik_sw_full66.csv'); fm = fopen(man, 'w'); fprintf(fm, 'column,kind,path\n');
for j = 1:size(cols,1), fprintf(fm, '%s,draws,%s\n', cols{j,1}, cols{j,2}); end
fclose(fm);
predlik_wcc(man, 'sw236full66', 236, {'all7', {'dy','dc','dinve','labobs','pinfobs','dw','robs'}; ...
    'pinf', {'pinfobs'}; 'labobs', {'labobs'}; 'six_noh', {'dy','dc','dinve','pinfobs','dw','robs'}});
end
