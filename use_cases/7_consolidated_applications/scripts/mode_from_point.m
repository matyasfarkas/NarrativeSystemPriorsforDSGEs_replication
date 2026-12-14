function mode_from_point(folder, modname, ref, startfile, tag, extra)
% Vintage check (2026-10-22): csminwel (mode_compute=4) on FOLDER/MODNAME.mod from the parameter vector of another
% mode file STARTFILE (full path), mapped by parameter name onto the reference mode FOLDER/REF.mat. Used to start the
% revised-data 1966Q1-2004Q4 Updated posterior (sw07_updated_s66r_p04) at the original-vintage published mode, to see
% whether a steep-slope mode exists on revised data. Output/<MODNAME>_mode.mat is backed up and restored, so the mode
% in use is not overwritten. Writes FOLDER/<MODNAME>_<TAG>_start.mat and FOLDER/<MODNAME>_<TAG>_mc4_mode.mat.
% EXTRA = further dynare macro arguments (p04 mods: '-DMH=0 -DNB=1 -DJS=0.2'). Run with matlab -singleCompThread.
% Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 6, extra = ''; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ %#ok<NUSED>
U = fullfile(fileparts(mfilename('fullpath')), '..', '..');
here = fullfile(U, folder); cd(here);
od = fullfile(here, modname, 'Output'); om = fullfile(od, [modname '_mode.mat']);
bk = fullfile(here, [modname '_mode_backup_' tag '.mat']); copyfile(om, bk);
s = load(startfile); sn = cellstr(s.parameter_names);
old = load(fullfile(here, [ref '.mat'])); tn = cellstr(old.parameter_names);
xparam1 = old.xparam1(:); parameter_names = old.parameter_names; fval = NaN; %#ok<NASGU>
% a reference without a Hessian (csminwel with COVA=0) is fine for check_mode_file.m, as in mode_repair.m (2026-10-30)
vs = {'xparam1', 'parameter_names', 'fval'};
if isfield(old, 'hh'), hh = old.hh; vs{end+1} = 'hh'; end %#ok<NASGU>
nmap = 0;
for i = 1:numel(tn)
    j = find(strcmp(sn, tn{i}));
    if ~isempty(j), xparam1(i) = s.xparam1(j); nmap = nmap + 1;
    else, fprintf('[start] %s not in the start file; kept at the reference mode %.4g\n', tn{i}, xparam1(i)); end
end
fprintf('[start] %s: %d of %d parameters from %s (its fval %.4f); reference %s fval %.4f\n', ...
        modname, nmap, numel(tn), startfile, s.fval, ref, old.fval);
st = sprintf('%s_%s_start', modname, tag);
save(fullfile(here, [st '.mat']), vs{:});
t0 = tic;
eval(sprintf('dynare %s -DMC=4 -DMF="%s" -DCOVA=0 %s noclearall nolog', modname, st, extra));
m = load(om);
copyfile(om, fullfile(here, sprintf('%s_%s_mc4_mode.mat', modname, tag)));
copyfile(bk, om); delete(bk);
pn = cellstr(M_.param_names); gp = @(n) M_.params(find(strcmp(pn, n), 1));
tp = gp('cprobp'); kc = (1-0.99*tp)*(1-tp)/tp; kk = kc/((gp('cfc')-1)*10+1);
fprintf('\n==FROMPOINT== %s tag=%s reference fval %.4f, new fval %.4f (%.0fs; Output mode restored)\n', ...
        modname, tag, old.fval, m.fval, toc(t0));
fprintf('==FROMPOINT== theta_p=%.4f theta_w=%.4f kc=%.5f kkim=%.5f cfc=%.4f crpi=%.4f crr=%.4f csigma=%.4f chabb=%.4f ctrend=%.4f\n', ...
        tp, gp('cprobw'), kc, kk, gp('cfc'), gp('crpi'), gp('crr'), gp('csigma'), gp('chabb'), gp('ctrend'));
end
