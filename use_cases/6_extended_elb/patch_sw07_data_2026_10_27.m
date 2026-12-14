function patch_sw07_data_2026_10_27(dryrun)
% Replace the seven SW07 observables in every extended-data file in use with the rebuilt series of
% build_sw07_dataset_2026_10_27.m (2026-10-27; user: "If everything is fine please replace the data everywhere").
% Files: the 17 of patch_hours_2026_10_22.m plus postcovid_supplydemand/usmodel_data_extended_covidmissing.mat and the two
% sd66/ template files (the sd66_* run folders are finished runs and are left alone; the Julia test files and the
% 230-row SW07 files are not touched). Per file: backup to 6_extended_elb/sw07data_backup_2026_10_27/, then for each of
% dc dinve dy labobs pinfobs dw robs: new value where the old one is not NaN, NaN where it is (COVID 2020Q1-Q3 in the
% covidmissing files, robs before 1954Q3, the shadow-rate files' robs mask); every other variable is kept (an observable absent from a file, e.g. dw in the r*/shadow files, is skipped: NaN -1 in the log); the .mat
% version (v7 / v7.3) is kept. Guards before writing: 314 rows; old labobs = the 2026-10-22 hours (the file is a current
% one); old pinfobs (1966Q1-2019Q4) and robs within .05 / 1e-6 of the rebuilt ones where both exist (alignment). After writing the file
% is reloaded and compared. DRYRUN = true (default) only checks and prints. Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 1, dryrun = true; end
here = fileparts(mfilename('fullpath')); root = fullfile(here, '..', '..', '..');
N = load(fullfile(here, 'usmodel_data_rebuilt_2026_10_27.mat')); H = load(fullfile(here, 'sw07_hours_2026_10_22.mat')); hr = H.labobs(:);
nm = {'dc','dinve','dy','labobs','pinfobs','dw','robs'};
F = {'NSP/use_cases/1_irf_matching/step2_estimate_sw07_with_irf_prior/usmodel_data_extended_covidmissing.mat'
     'NSP/use_cases/2_hf_mp_instruments/estimation/usmodel_data_hfext.mat'
     'NSP/use_cases/3_narrative_restrictions/post_pandemic/postcovid_supplydemand/NSP/data/usmodel_data_extended_without_emobs.mat'
     'NSP/use_cases/3_narrative_restrictions/post_pandemic/postcovid_supplydemand/usmodel_data_extended_without_emobs.mat'
     'NSP/use_cases/3_narrative_restrictions/post_pandemic/postcovid_supplydemand/usmodel_data_extended_covidmissing.mat'
     'NSP/use_cases/3_narrative_restrictions/post_pandemic/postcovid_supplydemand/sd66/usmodel_data_extended_without_emobs.mat'
     'NSP/use_cases/3_narrative_restrictions/post_pandemic/postcovid_supplydemand/sd66/usmodel_data_extended_covidmissing.mat'
     'NSP/use_cases/3_narrative_restrictions/volcker_disinflation/usmodel_data_extended_without_emobs.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_extended_covidmissing.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_extended_with_emobs_covidmissing_HFEXT.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_extended_with_emobs_covidmissing.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_extended_without_emobs.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_rstar_shadow_covidmissing.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_rstar_shadow_validation.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_shadow_covidmissing.mat'
     'NSP/use_cases/7_consolidated_applications/fit_eval/usmodel_data_extended_covidmissing.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_extended_with_emobs.mat'
     'NSP/use_cases/6_extended_elb/usmodel_data_extended_with_fg.mat'
     'NSP_replication/use_cases/6_extended_elb/usmodel_data_extended_without_emobs.mat'
     'NSP_replication/use_cases/6_extended_elb/usmodel_data_extended_with_emobs.mat'};
bd = fullfile(here, 'sw07data_backup_2026_10_27'); if ~dryrun && ~exist(bd, 'dir'), mkdir(bd); end
lg = fopen(fullfile(here, sprintf('patch_sw07_data_2026_10_27_%s.log', ternary(dryrun, 'dryrun', 'applied'))), 'w');
pr = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, lg}, 'UniformOutput', false);
pr('[patch] %s, %d files, rebuilt series %s\n', ternary(dryrun, 'DRY RUN', 'APPLY'), numel(F), fullfile(here, 'usmodel_data_rebuilt_2026_10_27.mat'));
nok = 0;
for i = 1:numel(F)
    f = fullfile(root, F{i}); assert(exist(f, 'file') == 2, 'missing %s', F{i});
    fid = fopen(f, 'r'); hdr = fread(fid, [1 128], '*char'); fclose(fid); v73 = contains(hdr, '7.3');
    S = load(f); assert(numel(S.dy) == 314, '%s: %d rows', F{i}, numel(S.dy));
    lo = S.labobs(:); m = ~isnan(lo) & ~isnan(hr); assert(max(abs(lo(m) - hr(m))) < 1e-6, '%s: labobs is not the 2026-10-22 hours', F{i});
    po = S.pinfobs(:); m = ~isnan(po); m(1:74) = false; m(291:end) = false; dpi = max(abs(po(m) - N.pinfobs(m))); assert(dpi < 0.05, '%s: pinfobs misaligned (max dev %.4f)', F{i}, dpi);
    msk = struct(); chg = zeros(1, 7); nn = zeros(1, 7);
    fn = nm; if ~isfield(S, "dw") && isfield(S, "dwobs"), fn{6} = "dwobs"; end   % r* files observe the real wage as dwobs
    ro = S.robs(:); m = ~isnan(ro); keep_robs = max(abs(ro(m) - N.robs(m))) > 1e-6;   % shadow-rate files: robs is the Wu-Xia splice, keep it
    for k = 1:7, if ~isfield(S, fn{k}) || (k == 7 && keep_robs), chg(k) = NaN; nn(k) = -1; continue; end; old = S.(fn{k}); msk.(nm{k}) = isnan(old(:)); v = N.(nm{k})(:); v(msk.(nm{k})) = NaN; v = reshape(v, size(old)); mm = ~isnan(v);
        chg(k) = max(abs(v(mm) - old(mm))); nn(k) = sum(~mm); S.(fn{k}) = v; end
    pr('[patch] %-112s v73=%d robs_kept=%d NaN %s | max|new-old| dc %.2f dinve %.2f dy %.2f lab %.2f pinf %.3f dw %.2f robs %.0e\n', F{i}, v73, keep_robs, mat2str(nn), chg);
    if dryrun, nok = nok + 1; continue; end
    b = fullfile(bd, strrep(F{i}, '/', '__')); if ~exist(b, 'file'), copyfile(f, b); end
    if v73, save(f, '-struct', 'S', '-v7.3'); else, save(f, '-struct', 'S', '-v7'); end
    R = load(f); ok = true;
    for k = 1:7, if ~isfield(R, fn{k}) || (k == 7 && keep_robs), continue; end; v = R.(fn{k})(:); mm = ~isnan(v); ok = ok && isequal(isnan(v), msk.(nm{k})) && max(abs(v(mm) - N.(nm{k})(mm))) < 1e-12; end
    ok = ok && isequal(sort(fieldnames(R)), sort(fieldnames(S)));
    assert(ok, '%s: verification after save failed', F{i}); nok = nok + 1;
end
pr('[patch] %s: %d/%d files OK%s\n', ternary(dryrun, 'dry run', 'applied'), nok, numel(F), ternary(dryrun, '', sprintf('; backups in %s', bd)));
fclose(lg);
end
function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
