function mode_repair(folder, modname, ref, srcfolder, srcmod, srcmh, tag, extra)
% Mode check from an MCMC draw (2026-10-21). The mode-6(short)+mode-4 recipe missed the 1966Q1-2004Q4 posterior
% mode of Updated by >= 14.6 and of HF by >= 10.4 log points (the chains visited higher log posteriors than the
% reported mode). This restarts mode_compute=4 (csminwel) from the highest-log-posterior draw of
% SRCFOLDER/SRCMOD/SRCMH/*_blck*.mat (SRCMH = 'metropolis' or 'metropolis_r1'), mapped by parameter name onto
% FOLDER/MODNAME.mod, and prints the fval of the reference mode FOLDER/REF.mat and the new fval. Used for the p04 columns (source = their own chains) and
% for the 1966Q1-2025Q4 table columns (source = the p04 chains of the same model).
% Writes FOLDER/<MODNAME>_<TAG>_start.mat and FOLDER/<MODNAME>_<TAG>_mc4_mode.mat. EXTRA = further dynare macro
% arguments (p04 mods: '-DMH=0 -DNB=1 -DJS=0.2'). Run with matlab -singleCompThread.
% Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 8, extra = ''; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ %#ok<NUSED>
U = fullfile(fileparts(mfilename('fullpath')), '..', '..');
% highest-log-posterior draw of the source chains
sd = fullfile(U, srcfolder, srcmod);
f = dir(fullfile(sd, srcmh, [srcmod '_mh*_blck*.mat'])); best = -Inf;
for i = 1:numel(f)
    z = load(fullfile(f(i).folder, f(i).name), 'x2', 'logpo2');
    [v, k] = max(z.logpo2);
    if v > best, best = v; xs = z.x2(k,:)'; src = f(i).name; end
end
rs = load(fullfile(sd, 'Output', [srcmod '_results.mat']), 'bayestopt_');
sn = cellstr(rs.bayestopt_.name);
fprintf('[repair] source %s/%s: best log posterior %.4f (%s)\n', srcmod, srcmh, best, src);
% target: reference mode (the one in use) and parameter names
here = fullfile(U, folder); cd(here);
od = fullfile(here, modname, 'Output');
old = load(fullfile(here, [ref '.mat']));
tn = cellstr(old.parameter_names);
xparam1 = old.xparam1(:); parameter_names = old.parameter_names; fval = NaN; %#ok<NASGU>
% the newhrs_start.m modes (csminwel with COVA=0, 2026-10-22) carry no Hessian; check_mode_file.m accepts a file without hh
vs = {'xparam1', 'parameter_names', 'fval'};
if isfield(old, 'hh'), hh = old.hh; vs{end+1} = 'hh'; end %#ok<NASGU>
nmap = 0;
for i = 1:numel(tn)
    j = find(strcmp(sn, tn{i}));
    if ~isempty(j), xparam1(i) = xs(j); nmap = nmap + 1;
    else, fprintf('[repair] %s not in the source; kept at the old mode %.4g\n', tn{i}, xparam1(i)); end
end
fprintf('[repair] %s: %d of %d parameters taken from the source draw; reference %s fval %.4f\n', modname, nmap, numel(tn), ref, old.fval);
st = sprintf('%s_%s_start', modname, tag);
save(fullfile(here, [st '.mat']), vs{:});
t0 = tic;
eval(sprintf('dynare %s -DMC=4 -DMF="%s" %s noclearall nolog', modname, st, extra));
m = load(fullfile(od, [modname '_mode.mat']));
copyfile(fullfile(od, [modname '_mode.mat']), fullfile(here, sprintf('%s_%s_mc4_mode.mat', modname, tag)));
lap = NaN; try, lap = oo_.MarginalDensity.LaplaceApproximation; catch, end
pn = cellstr(M_.param_names); gp = @(s) M_.params(find(strcmp(pn, s), 1));
tp = gp('cprobp'); kc = (1-0.99*tp)*(1-tp)/tp; kk = kc/((gp('cfc')-1)*10+1);
fprintf('\n==REPAIR== %s tag=%s old fval %.4f -> new fval %.4f (gain %.3f) Laplace %.4f kernel=%d nobs=%d (%.0fs)\n', ...
        modname, tag, old.fval, m.fval, old.fval - m.fval, lap, options_.prior_restrictions.status, options_.nobs, toc(t0));
fprintf('==REPAIR== theta_p=%.4f theta_w=%.4f kc=%.5f kkim=%.5f cfc=%.4f crpi=%.4f crr=%.4f csigma=%.4f chabb=%.4f crhob=%.4f\n', ...
        tp, gp('cprobw'), kc, kk, gp('cfc'), gp('crpi'), gp('crr'), gp('csigma'), gp('chabb'), gp('crhob'));
end
