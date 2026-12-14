function point_from_matfile(matfile, col)
% Writes s66final/point_<COL>.csv ("name,value", SE_ prefix stripped) from a Dynare mode file MATFILE (xparam1,
% parameter_names), for columns without a harvest (VIX mode-4, S/D run_sd66). Refuses to overwrite.
% 2026-10-24. Copyright 2026 Z. Jakab & M. Farkas.
P = fullfile(fileparts(mfilename('fullpath')), 's66final');
f = fullfile(P, sprintf('point_%s.csv', col));
assert(~exist(f, 'file'), '%s exists', f);
mm = load(matfile, 'xparam1', 'parameter_names');
pn = regexprep(cellstr(mm.parameter_names), '^SE_', '');
fid = fopen(f, 'w');
for i = 1:numel(pn), fprintf(fid, '%s,%.12g\n', pn{i}, mm.xparam1(i)); end
fclose(fid);
fval = NaN; s = whos('-file', matfile); if any(strcmp({s.name}, 'fval')), load(matfile, 'fval'); end
fprintf('==POINT== %s <- %s (%d parameters, fval %.4f)\n', f, matfile, numel(pn), fval);
end
