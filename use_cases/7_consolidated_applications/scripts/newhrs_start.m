function newhrs_start(folder, modname, oldmode, extra)
% Start of the re-estimation on the corrected hours data (2026-10-22; build_sw07_hours.py, patch_hours_2026_10_22.m).
% FOLDER/MODNAME.mod = a make_p04_mods.py copy (_f66: 1966Q1-2025Q4, _p04: 1966Q1-2004Q4). Two csminwel runs
% (mode_from_point.m): from the published SW07 mode (1_irf_matching/SW07 Baseline, estimated on correct-scale hours) and
% from OLDMODE (FOLDER/OLDMODE.mat, the column's mode on the old hours data); parameters the published mode does not have
% are taken from OLDMODE. The better of the two goes to FOLDER/<MODNAME>_nh0_mode.mat, <MODNAME>_mc4_mode.mat (start
% of the 'mh' stage of p04_estimate.m) and Output/<MODNAME>_mode.mat. EXTRA as in mode_from_point.m.
% Run with matlab -singleCompThread. Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 4, extra = '-DMH=0 -DNB=1 -DJS=0.2'; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ %#ok<NUSED>
U = fullfile(fileparts(mfilename('fullpath')), '..', '..');
here = fullfile(U, folder); cd(here);
od = fullfile(here, modname, 'Output'); om = fullfile(od, [modname '_mode.mat']);
% one Dynare call at OLDMODE (no optimization) so that Output exists; prints the old mode's value on the new data
eval(sprintf('dynare %s -DMC=0 -DMF="%s" -DCOVA=0 %s noclearall nolog', modname, oldmode, extra));
copyfile(fullfile(here, [oldmode '.mat']), om);
publ = fullfile(U, '1_irf_matching', 'SW07 Baseline', 'Smets_Wouters_2007_45_mode.mat');
mode_from_point(folder, modname, oldmode, publ, 'nhpubl', extra);
mode_from_point(folder, modname, oldmode, fullfile(here, [oldmode '.mat']), 'nhold', extra);
a = load(fullfile(here, [modname '_nhpubl_mc4_mode.mat'])); b = load(fullfile(here, [modname '_nhold_mc4_mode.mat']));
if a.fval <= b.fval, best = 'nhpubl'; else, best = 'nhold'; end
src = fullfile(here, sprintf('%s_%s_mc4_mode.mat', modname, best));
copyfile(src, fullfile(here, [modname '_nh0_mode.mat'])); copyfile(src, fullfile(here, [modname '_mc4_mode.mat'])); copyfile(src, om);
fprintf('\n==NEWHRS START== %s: from published SW07 mode %.4f, from old mode %.4f -> %s kept (nobs %d)\n', ...
        modname, a.fval, b.fval, best, options_.nobs);
end
