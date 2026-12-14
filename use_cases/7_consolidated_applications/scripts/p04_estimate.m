function p04_estimate(folder, modname, mf0, mh, nb, js, stages)
% 1966Q1-2004Q4 posterior of one column (2026-10-20), for the h-step predictive likelihood (predlik_wcc.m).
% FOLDER/MODNAME.mod is a make_p04_mods.py copy (nobs=156). Stages (default 'mode+mh'):
%   mode : short mode-6 from the column's 1966Q1-2025Q4 mode MF0, then csminwel polish  -> <mod>_mc6/mc4_mode.mat
%   mh   : RWMH from the polished mode (Hessian proposal). A 2 x 2000 pilot at mh_jscale JS sets the scale for
%          acceptance ~0.30, then MH draws x NB blocks, mh_drop 0.2 (the metropolis folder is cleared first)
%   jcov : rerun with the pooled covariance of earlier draws (MF0 = their CSV) as proposal, from the earlier mode
%   mh6  : instead of mh when the Hessian at the mode is not positive definite: mode-6 from the mode-4 point into MH
% Prints whether the system-prior kernel is active, fval, and run times. Run with matlab -singleCompThread.
% Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 7, stages = 'mode+mh'; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ %#ok<NUSED>
U = fullfile(fileparts(mfilename('fullpath')), '..', '..');
here = fullfile(U, folder); cd(here);
od = fullfile(here, modname, 'Output');
m4 = [modname '_mc4_mode'];
if contains(stages, 'mode')
    mf = mf0;
    for mc = [6 4]
        t0 = tic;
        eval(sprintf('dynare %s -DMC=%d -DMF="%s" -DMH=0 -DNB=1 -DJS=0.2 noclearall nolog', modname, mc, mf));
        mf = sprintf('%s_mc%d_mode', modname, mc);
        copyfile(fullfile(od, [modname '_mode.mat']), fullfile(here, [mf '.mat']));
        m = load(fullfile(here, [mf '.mat']));
        fprintf('\n==P04 MODE== %s mc=%d fval=%.4f kernel=%d nobs=%d (%.0fs)\n', modname, mc, m.fval, ...
                options_.prior_restrictions.status, options_.nobs, toc(t0));
    end
end
if contains(stages, 'mh') && ~contains(stages, 'mh6') && ~contains(stages, 'jcov')
    md = fullfile(here, modname, 'metropolis');
    % scale pilot: 2 x 2000 draws at JS, then rescale so acceptance is near 0.30 (acceptance ~ proportional to 1/js)
    if exist(md, 'dir'), rmdir(md, 's'); end
    t0 = tic;
    eval(sprintf('dynare %s -DMC=0 -DMF="%s" -DMH=2000 -DNB=2 -DJS=%g noclearall nolog', modname, m4, js));
    h = load(fullfile(md, [modname '_mh_history_0.mat'])); acc = h.record.AcceptanceRatio;
    js1 = min(max(js * mean(acc) / 0.30, 0.05), 1.5);
    fprintf('\n==P04 PILOT== %s jscale %g -> acceptance %s (%.0fs); long run jscale %.3f\n', modname, js, mat2str(acc, 3), toc(t0), js1);
    rmdir(md, 's');
    t0 = tic;
    eval(sprintf('dynare %s -DMC=0 -DMF="%s" -DMH=%d -DNB=%d -DJS=%g noclearall nolog', modname, m4, mh, nb, js1));
    h = load(fullfile(md, [modname '_mh_history_0.mat']));
    fprintf('\n==P04 MH== %s draws=%d blocks=%d jscale=%.3f kernel=%d nobs=%d acceptance %s (%.0fs, %.4fs per draw per block)\n', ...
            modname, mh, nb, js1, options_.prior_restrictions.status, options_.nobs, mat2str(h.record.AcceptanceRatio, 3), ...
            toc(t0), toc(t0)/(mh*nb));
end
if contains(stages, 'mh6')
    % fallback when the Hessian at the polished mode is not positive definite (chol error in the MH start):
    % mode-6 from the mode-4 point, whose MCMC-based covariance (positive definite) and scale feed the RWMH
    % in the same Dynare call (dynare_estimation_1.m sets mh_jscale = Scale for mode_compute=6)
    md = fullfile(here, modname, 'metropolis');
    if exist(md, 'dir'), rmdir(md, 's'); end
    t0 = tic;
    eval(sprintf('dynare %s -DMC=6 -DMF="%s" -DMH=%d -DNB=%d -DJS=%g noclearall nolog', modname, m4, mh, nb, js));
    h = load(fullfile(md, [modname '_mh_history_0.mat']));
    fprintf('\n==P04 MH== %s (mh6) draws=%d blocks=%d jscale=%.3f kernel=%d nobs=%d acceptance %s (%.0fs)\n', ...
            modname, mh, nb, options_.mh_jscale, options_.prior_restrictions.status, options_.nobs, ...
            mat2str(h.record.AcceptanceRatio, 3), toc(t0));
end
if contains(stages, 'jcov')
    % rerun with the pooled covariance of the previous round's harvested draws (DRAWSCSV = s66final/draws_<col>_10k.csv,
    % passed as MF0 here) as the RWMH proposal; start at the mode of the previous round (copied to <mod>_r1_mode.mat).
    % set_mcmc_jumping_covariance.m (Dynare 6.3) inverts the file matrix, so the file holds inv(covariance).
    T = readtable(mf0, 'VariableNamingRule', 'preserve');
    r = load(fullfile(od, '..', 'Output', [modname '_results.mat']), 'bayestopt_');
    nm = regexprep(cellstr(r.bayestopt_.name), '^SE_', ''); X = zeros(height(T), numel(nm));
    for k = 1:numel(nm), X(:,k) = T.(nm{k}); end
    jumping_covariance = inv(cov(X)); save(fullfile(here, [modname '_jcov.mat']), 'jumping_covariance');
    % round k ('jcov' = 1, 'jcov2' = 2, ...): start mode <mod>_r<k>_mode.mat = Output/<mod>_mode.mat at the first call
    % (round 2 starts at the mode_repair.m mode), proposal file <mod>_jcov<k>.mat (round 1: <mod>_jcov.mat)
    rk = regexp(stages, 'jcov(\d*)', 'tokens', 'once'); rk = rk{1}; if isempty(rk), rk = '1'; end
    jf = [modname '_jcov'];
    if ~strcmp(rk, '1'), jf = [jf rk]; movefile(fullfile(here, [modname '_jcov.mat']), fullfile(here, [jf '.mat'])); end
    r1 = sprintf('%s_r%s_mode', modname, rk);
    if ~exist(fullfile(here, [r1 '.mat']), 'file'), copyfile(fullfile(od, [modname '_mode.mat']), fullfile(here, [r1 '.mat'])); end
    md = fullfile(here, modname, 'metropolis');
    jarg = sprintf('-DMC=0 -DMF="%s" -DCOVA=0 -DJCOV="%s"', r1, jf);
    % scale pilots (2 x 5000): acceptance falls much faster than 1/jscale with this proposal (Updated, 2026-10-21:
    % 0.30 -> 0.03, 0.15 -> 0.15, 0.075 -> 0.45), so halve or double JS until two pilots bracket acceptance 0.25,
    % then interpolate log(acceptance) linearly in log(jscale) between the bracketing pair; stop in [0.20, 0.35]
    pj = []; pa = [];
    for it = 1:6
        if exist(md, 'dir'), rmdir(md, 's'); end
        t0 = tic;
        eval(sprintf('dynare %s %s -DMH=5000 -DNB=2 -DJS=%g noclearall nolog', modname, jarg, js));
        h = load(fullfile(md, [modname '_mh_history_0.mat'])); acc = mean(h.record.AcceptanceRatio);
        fprintf('\n==P04 PILOT== %s (jcov) jscale %.4g -> acceptance %s (%.0fs)\n', modname, js, mat2str(h.record.AcceptanceRatio, 3), toc(t0));
        pj(end+1) = js; pa(end+1) = acc; %#ok<AGROW>
        if acc >= 0.20 && acc <= 0.35, break; end
        lo = pa < 0.25; hi = pa > 0.25;
        if any(lo) && any(hi)
            [~, i] = min(pj + 1e9 * ~lo); [~, k] = max(pj - 1e9 * ~hi);   % smallest js below target, largest above
            js = exp(log(pj(k)) + (log(0.25) - log(pa(k))) * (log(pj(i)) - log(pj(k))) / (log(pa(i)) - log(pa(k))));
        elseif acc < 0.25, js = js / 2; else, js = js * 2; end
    end
    assert(acc >= 0.20 && acc <= 0.35, 'jcov pilots did not reach acceptance in [0.20, 0.35]');
    js1 = js;
    fprintf('==P04 PILOT== %s (jcov) long run jscale %.4f\n', modname, js1);
    rmdir(md, 's'); t0 = tic;
    eval(sprintf('dynare %s %s -DMH=%d -DNB=%d -DJS=%g noclearall nolog', modname, jarg, mh, nb, js1));
    h = load(fullfile(md, [modname '_mh_history_0.mat']));
    fprintf('\n==P04 MH== %s (jcov) draws=%d blocks=%d jscale=%.3f kernel=%d nobs=%d acceptance %s (%.0fs)\n', ...
            modname, mh, nb, js1, options_.prior_restrictions.status, options_.nobs, mat2str(h.record.AcceptanceRatio, 3), toc(t0));
end
fprintf('==P04 DONE== %s\n', modname);
end
