function make_sw_starts()
% Start vectors for run_rwmh_sw_s66.sh (2026-10-27): for each spec, row k = the highest-log-posterior draw of chain k of the
% corrected-hours run (output_elb2019_<elb|ei>_rwmh_s66_nh_c<k>, output_ei_irfonly_2004_rwmh_s66_nh_c<k>), 36 parameters in
% the rwmh_draws.csv order (ea..calfa; header as nh_starts_upd66r1draws.csv). Copyright 2026 Z. Jakab & M. Farkas.
here = fileparts(mfilename('fullpath')); B = fullfile(here, 'julia_hmc', 'ELBNSPHMC');
hdr = strsplit(strtrim(fileread(fullfile(here, 'nh_starts_upd66r1draws.csv'))), newline); hdr = hdr{1};
S = {'elb', 'output_elb2019_elb_rwmh_s66_nh_c%d'; 'ei', 'output_elb2019_ei_rwmh_s66_nh_c%d'; 'ei2004', 'output_ei_irfonly_2004_rwmh_s66_nh_c%d'};
for s = 1:3
    out = fullfile(here, sprintf('sw_starts_%s.csv', S{s,1})); fo = fopen(out, 'w'); fprintf(fo, '%s\n', hdr);
    for k = 1:4
        T = readtable(fullfile(B, sprintf(S{s,2}, k), 'rwmh_draws.csv')); assert(width(T) == 37 && strcmp(T.Properties.VariableNames{end}, 'lp'));
        [lp, i] = max(T.lp); x = T{i, 1:36};
        fprintf(fo, '%s\n', strjoin(arrayfun(@(v) sprintf('%.15g', v), x, 'uni', 0), ','));
        fprintf('[starts] %-7s chain %d: %d draws, max lp %.2f (cprobp %.3f, crpi %.3f)\n', S{s,1}, k, height(T), lp, x(22), x(27));
    end
    fclose(fo);
end
end
