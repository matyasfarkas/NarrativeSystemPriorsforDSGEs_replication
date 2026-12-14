function predlik_fullpost_ai()
% 2026-11-18: the AI Great Recession column (ELBNSPHMC/output_ai_gfc, four chains), scored with the same estimator,
% sample and subsets as predlik_fullpost.m under tag sw236full66aigfc (copy of predlik_fullpost_sd.m).
here = fileparts(mfilename('fullpath')); S = fullfile(here, 's66final');
J = fullfile(here, '..', '..', '6_extended_elb', 'julia_hmc', 'ELBNSPHMC');
old = fullfile(S, 'draws_aigfc66_full.csv');
ad = getenv('AI_DIR'); if isempty(ad), ad = 'output_ai_gfc'; end
fs = dir(fullfile(J, ad, 'draws_seed*.csv')); T = table();
for f = 1:numel(fs)
    t = readtable(fullfile(fs(f).folder, fs(f).name), 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    T = [T; t(:, 1:36)]; %#ok<AGROW>
end
T.Properties.VariableNames = regexprep(T.Properties.VariableNames, '^z_', '');
writetable(T, old);
fprintf('[fullpost-ai] %d draws from %d chains, mean cprobp %.4f\n', height(T), numel(fs), mean(T.cprobp));
man = fullfile(S, 'manifest_predlik_sw_full66_aigfc.csv'); fm = fopen(man, 'w'); fprintf(fm, 'column,kind,path\n');
fprintf(fm, 'aigfc,draws,%s\n', old); fclose(fm);
predlik_wcc(man, 'sw236full66aigfc', 236, {'all7', {'dy','dc','dinve','labobs','pinfobs','dw','robs'}; ...
    'pinf', {'pinfobs'}; 'labobs', {'labobs'}; 'six_noh', {'dy','dc','dinve','pinfobs','dw','robs'}});
disp('==PREDLIK AI DONE==')
end
