function point_mean_from_draws(col, outcol, chains, nchains)
% Writes s66final/point_<OUTCOL>_mean.csv ("name,value") = posterior mean of s66final/draws_<COL>_10k.csv
% (predlik_dynare_draws / predlik_julia_draws harvest: NCHAINS equal blocks of rows, chain order kept). CHAINS (optional)
% = the chains to average (e.g. [1 2 4]); default all. Shock names z_ea..z_ew are written as ea..ew. Refuses to
% overwrite. 2026-10-27 (SW07 data rebuild). Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 2 || isempty(outcol), outcol = col; end
if nargin < 4 || isempty(nchains), nchains = 4; end
P = fullfile(fileparts(mfilename('fullpath')), 's66final');
f = fullfile(P, sprintf('point_%s_mean.csv', outcol)); assert(~exist(f, 'file'), '%s exists', f);
T = readtable(fullfile(P, sprintf('draws_%s_10k.csv', col)), 'VariableNamingRule', 'preserve');
nb = floor(height(T) / nchains); keep = false(height(T), 1);
if nargin < 3 || isempty(chains), chains = 1:nchains; end
for c = chains, keep((c-1)*nb+1:c*nb) = true; end
vn = T.Properties.VariableNames; vn = vn(~strcmp(vn, 'lp') & ~strcmp(vn, 'logw')); nm = regexprep(vn, '^z_', '');
fid = fopen(f, 'w');
for k = 1:numel(vn), fprintf(fid, '%s,%.12g\n', nm{k}, mean(T.(vn{k})(keep))); end
fclose(fid);
fprintf('[point mean] %s -> %s: %d of %d draws (chains %s), %d parameters\n', col, f, sum(keep), height(T), mat2str(chains), numel(nm));
end
