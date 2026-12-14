function predlik_dynare_draws(folder, modname, col, ndraw, dropchains)
% Harvest a Dynare RWMH posterior (2026-10-20) into s66final/draws_<COL>_10k.csv for predlik_wcc.m.
% FOLDER/MODNAME/metropolis/MODNAME_mh<k>_blck<b>.mat (x2 = draws, logpo2 = log posterior), names from
% MODNAME_results.mat (bayestopt_.name; shock std devs carry the shock name). Per chain: drop the first
% options_.mh_drop share, then take NDRAW/nblck draws evenly spaced in chain order (default NDRAW 10,000).
% Chains with acceptance below 1% (stuck at their start) are dropped and reported. Prints diagnostics: Gelman-Rubin R-hat across chains (on the kept halves) for every parameter.
% Extra parameters (measurement-error std devs, r* parameters) are written too; predlik_wcc.m reads the 36 by name.
% Also writes s66final/point_<COL>_mode.csv from FOLDER/MODNAME/Output/MODNAME_mode.mat (mode of the last Dynare call).
% DROPCHAINS (optional, 2026-10-23): chain numbers left out by the authors' decision (IRF 1966Q1-2025Q4: chain 3 sat in
% a different region; the best mode found was a corner at the cprobp/cprobw/crpi bounds that no draw reached). With
% DROPCHAINS, point_<COL>_mode.csv holds the highest-log-posterior draw of the kept chains instead of the Output mode.
% Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 4 || isempty(ndraw), ndraw = 10000; end
if nargin < 5, dropchains = []; end
U = fullfile(fileparts(mfilename('fullpath')), '..', '..');
d = fullfile(U, folder, modname);
r = load(fullfile(d, 'Output', [modname '_results.mat']), 'bayestopt_', 'options_');
names = regexprep(cellstr(r.bayestopt_.name), '^SE_', '');
f = dir(fullfile(d, 'metropolis', [modname '_mh*_blck*.mat']));
tok = regexp({f.name}, '_mh(\d+)_blck(\d+)\.mat$', 'tokens', 'once');
k = cellfun(@(t) str2double(t{1}), tok); b = cellfun(@(t) str2double(t{2}), tok);
nb = max(b); X = cell(nb,1); LP = cell(nb,1);
for j = 1:nb
    [~, o] = sort(k(b == j)); fj = f(b == j); fj = fj(o);
    for i = 1:numel(fj)
        z = load(fullfile(fj(i).folder, fj(i).name), 'x2', 'logpo2');
        X{j} = [X{j}; z.x2]; LP{j} = [LP{j}; z.logpo2];
    end
end
% drop chains that never moved (acceptance < 1%; e.g. HF p04 chain 4, 2026-10-21) and say so
h = load(fullfile(d, 'metropolis', [modname '_mh_history_0.mat'])); acc = h.record.AcceptanceRatio;
keep = acc(:)' >= 0.01;
for j = find(~keep), fprintf('[harvest] %s: chain %d DROPPED (acceptance %.4f)\n', modname, j, acc(j)); end
for j = dropchains, keep(j) = false; fprintf('[harvest] %s: chain %d DROPPED (authors'' decision)\n', modname, j); end
X = X(keep); LP = LP(keep); nb = numel(X);
n = min(cellfun(@(x) size(x,1), X)); n0 = floor(r.options_.mh_drop * n) + 1;
fprintf('[harvest] %s: %d chains x %d draws, keeping %d:%d\n', modname, nb, n, n0, n);
K = cellfun(@(x) x(n0:n,:), X, 'UniformOutput', false);
m = size(K{1},1); p = size(K{1},2);
cm = cell2mat(cellfun(@(x) mean(x,1), K, 'UniformOutput', false));
cv = cell2mat(cellfun(@(x) var(x,0,1), K, 'UniformOutput', false));
W = mean(cv,1); B = m * var(cm,0,1); Rhat = sqrt(((m-1)/m * W + B/m) ./ W);
[mx, ix] = max(Rhat);
fprintf('[harvest] %s: R-hat max %.3f (%s), %d of %d parameters above 1.1\n', modname, mx, names{ix}, sum(Rhat > 1.1), p);
kj = find(keep); for j = 1:nb, fprintf('[harvest] chain %d: mean log posterior %.2f\n', kj(j), mean(LP{j}(n0:n))); end
per = floor(ndraw / nb); D = [];
for j = 1:nb
    idx = round(linspace(1, m, per)); D = [D; K{j}(idx,:)]; %#ok<AGROW>
end
T = array2table(D, 'VariableNames', names);
out = fullfile(fileparts(mfilename('fullpath')), 's66final', sprintf('draws_%s_10k.csv', col));
writetable(T, out);
writetable(table(names(:), Rhat(:), 'VariableNames', {'parameter','rhat'}), ...
           fullfile(fileparts(out), sprintf('rhat_%s.csv', col)));
% mode of the LAST Dynare call (Output/<mod>_mode.mat): for the mh6 runs this is the mode-6 result, which improved
% on the mode-4 point by 16.5 (Updated), 2.2 (HF) and 18.7 (r*) log points (2026-10-21); for mh runs it is the
% mode-4 point (mode_compute=0)
mm = load(fullfile(d, 'Output', [modname '_mode.mat']), 'xparam1', 'parameter_names', 'fval');
fprintf('[harvest] %s: mode fval %.4f\n', modname, mm.fval);
if ~isempty(dropchains)   % point = best draw of the kept chains (over the full kept chains, burn-in included)
    bl = -Inf; for j = 1:nb, [v, i] = max(LP{j}); if v > bl, bl = v; bx = X{j}(i,:); bj = kj(j); end, end
    pm = regexprep(cellstr(mm.parameter_names), '^SE_', ''); assert(isequal(pm(:), names(:)));
    fprintf('[harvest] %s: point = best draw of the kept chains, log posterior %.4f (chain %d), instead of the Output mode\n', modname, bl, bj);
    mm.xparam1 = bx(:);
end
pn = regexprep(cellstr(mm.parameter_names), '^SE_', '');
fid = fopen(fullfile(fileparts(out), sprintf('point_%s_mode.csv', col)), 'w');
for i = 1:numel(pn), fprintf(fid, '%s,%.12g\n', pn{i}, mm.xparam1(i)); end
fclose(fid);
fprintf('==HARVEST== %s -> %s (%d draws) + point_%s_mode.csv\n', col, out, size(D,1), col);
end
