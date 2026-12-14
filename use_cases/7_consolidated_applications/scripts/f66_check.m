function f66_check(folder, modname, tablemode, stage)
% MCMC check of a 1966Q1-2025Q4 table mode (2026-10-22). MODNAME = the _f66 copy (make_p04_mods.py --full),
% TABLEMODE = the mode file of the table column in FOLDER (e.g. upd66r_old_mc4_mode).
%   'init': copy TABLEMODE to <MODNAME>_r1_mode.mat (start of jcov round 1, p04_estimate.m), run Dynare once at it
%           (no optimization, no MCMC) so <MODNAME>/Output exists, and put TABLEMODE in Output/<MODNAME>_mode.mat
%           (read by the harvester, predlik_dynare_draws.m). The jcov pilot's mh_history (InitialLogPost) checks the fval.
%   'pick': after mode_repair.m: keep the repaired mode in Output only if it improves on TABLEMODE, else restore it.
% Run with matlab -singleCompThread. Copyright 2026 Z. Jakab & M. Farkas.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ %#ok<NUSED>
U = fullfile(fileparts(mfilename('fullpath')), '..', '..');
here = fullfile(U, folder); cd(here);
od = fullfile(here, modname, 'Output'); om = fullfile(od, [modname '_mode.mat']);
tm = load(fullfile(here, [tablemode '.mat']));
switch stage
    case 'init'
        copyfile(fullfile(here, [tablemode '.mat']), fullfile(here, [modname '_r1_mode.mat']));
        eval(sprintf('dynare %s -DMC=0 -DMF="%s_r1_mode" -DMH=0 -DNB=1 -DJS=0.2 -DCOVA=0 noclearall nolog', modname, modname));
        copyfile(fullfile(here, [tablemode '.mat']), om);
        fprintf('\n==F66 INIT== %s: table mode %s fval %.4f; nobs %d first_obs %d\n', ...
                modname, tablemode, tm.fval, options_.nobs, options_.first_obs);
    case 'pick'
        m = load(om);
        if m.fval < tm.fval
            fprintf('\n==F66 PICK== %s: repaired mode %.4f improves on the table mode %.4f by %.3f; kept\n', modname, m.fval, tm.fval, tm.fval - m.fval);
        else
            copyfile(fullfile(here, [tablemode '.mat']), om);
            fprintf('\n==F66 PICK== %s: repaired mode %.4f does not improve on the table mode %.4f; table mode restored\n', modname, m.fval, tm.fval);
        end
end
end
