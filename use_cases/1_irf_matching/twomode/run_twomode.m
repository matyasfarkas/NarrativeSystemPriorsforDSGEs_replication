function run_twomode()
% 2026-11-09: do the two posterior modes of SW07 documented by Farkas and Tatar (2023, IMFS WP 144, Table 7) differ in how
% well they match the HF-identified monetary-policy response that the IRF prior targets (Canova et al. 2026)?
% Model, priors, data and sample = the Published column (6_extended_elb/sw07_published_mc6_p04.mod: original-vintage SW07
% data, first_obs=75, nobs=156, presample=4, prior_trunc=0), copied to tm_base.mod (cova_compute=0) and tm_irf.mod (+ the
% paper's IRF kernel, Smets_Wouters_2007_45_irf_s66t_prior_restrictions.m, unchanged).
% Farkas-Tatar estimate on 1960Q1-2004Q4 and report (their footnote 33) that the results hold on 1966Q1-2004Q4. Their Table 7
% gives posterior means rounded to two decimals, not modes; we therefore (1) evaluate at the reported points as given and
% (2) run csminwel (mode_compute=4) from each, without and then with the IRF kernel. No Laplace odds (Hessians not trusted).
% For each point: log-likelihood, SW07 log prior, IRF-kernel log density, kappa (Kimball, eps_p=10), price-markup
% parameters, and the normalised IRFs (25bp quarterly funds-rate impact, as in the kernel) at h=1,4,8,16 next to the target.
% Also the Farkas-Tatar Figure 11 comparison: responses to a one-std MP shock with the shock std of their original mode.
% Output: twomode_points.csv, twomode_irfs.csv (this folder). Run with matlab -singleCompThread.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
here = fileparts(mfilename('fullpath')); cd(here);
addpath(fullfile(here, '..', 'step2_estimate_sw07_with_irf_prior'));          % the IRF kernel
global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info
E = '-DMH=0 -DNB=1 -DJS=0.2';
tg = load(fullfile(here, '..', 'output', 'hf_irfs.mat'), 'irf_var_mean', 'irf_var_std', 'H'); H = tg.H;

% ---- base context at the Published mode (reference check)
eval(sprintf('dynare tm_base -DMC=0 -DMF="publ_mode" %s noclearall nolog', E));
C = ctx();
names = regexprep(cellstr(bayestopt_.name), '^SE_', '');
pm = load('publ_mode.mat'); xp = mapx(pm, names);
r = evalpoint(xp, C, tg);
fprintf('[check] Published mode: file fval %.4f, here -(LL+lnprior) %.4f\n', pm.fval, -(r.LL + r.lnp));
assert(abs(pm.fval + r.LL + r.lnp) < 1e-4);

% ---- Farkas-Tatar Table 7 points (posterior means, two decimals)
ftn = {'csadjcost','csigma','chabb','cprobw','csigl','cprobp','cindw','cindp','czcap','cfc','crpi','crr','cry','crdy', ...
       'constepinf','constebeta','constelab','ctrend','calfa','ea','eb','eg','eqs','em','epinf','ew', ...
       'crhoa','crhob','crhog','crhoqs','crhoms','crhopinf','crhow','cmap','cmaw','cgy'};
alt  = [5.43 1.41 0.69 0.80 2.13 0.80 0.52 0.31 0.40 1.63 1.97 0.85 0.13 0.22 0.67 0.14 0.61 0.46 0.21 ...
        0.48 0.21 0.52 0.45 0.23 0.21 0.23  0.97 0.41 0.97 0.71 0.13 0.93 0.97 0.98 0.91 0.57];
orig = [5.93 1.41 0.73 0.75 2.10 0.65 0.56 0.24 0.46 1.65 2.04 0.82 0.10 0.21 0.67 0.13 0.88 0.47 0.21 ...
        0.48 0.24 0.52 0.46 0.23 0.13 0.25  0.98 0.27 0.97 0.69 0.17 0.96 0.97 0.80 0.89 0.57];
assert(numel(ftn) == 36 && numel(alt) == 36 && numel(orig) == 36 && all(ismember(names, ftn)) && all(ismember(ftn, names)));
P = {}; % rows: label, x
P(end+1,:) = {'publ_mode', xp};
for k = 1:2
    if k == 1, v = orig; lab = 'FT_orig_point'; else, v = alt; lab = 'FT_alt_point'; end
    x = zeros(numel(names),1); for i = 1:numel(names), x(i) = v(strcmp(ftn, names{i})); end
    P(end+1,:) = {lab, x}; %#ok<AGROW>
    xparam1 = x; parameter_names = char(names); fval = NaN; %#ok<NASGU>
    save(sprintf('%s_start.mat', lab), 'xparam1', 'parameter_names', 'fval');
end

% ---- local modes without the kernel (csminwel from each start)
starts = {'FT_orig_point', 'FT_alt_point'};
for k = 1:2
    eval(sprintf('dynare tm_base -DMC=4 -DMF="%s_start" %s noclearall nolog', starts{k}, E));
    copyfile(fullfile('tm_base', 'Output', 'tm_base_mode.mat'), sprintf('base_from_%s_mode.mat', starts{k}));
    m = load(sprintf('base_from_%s_mode.mat', starts{k}));
    P(end+1,:) = {sprintf('mode_from_%s', starts{k}), mapx(m, names)}; %#ok<AGROW>
end
% ---- local modes with the IRF kernel, from each kernel-free mode
for k = 1:2
    eval(sprintf('dynare tm_irf -DMC=4 -DMF="base_from_%s_mode" %s noclearall nolog', starts{k}, E));
    assert(options_.prior_restrictions.status == 1);
    copyfile(fullfile('tm_irf', 'Output', 'tm_irf_mode.mat'), sprintf('irf_from_%s_mode.mat', starts{k}));
    m = load(sprintf('irf_from_%s_mode.mat', starts{k}));
    x = mapx(m, names); P(end+1,:) = {sprintf('irfmode_from_%s', starts{k}), x}; %#ok<AGROW>
    r = evalpoint(x, C, tg);
    fprintf('[check] IRF mode from %s: file fval %.4f, here -(LL+lnprior+logK) %.4f\n', starts{k}, m.fval, -(r.LL + r.lnp + r.lk));
end

% ---- evaluate and write
f1 = fopen('twomode_points.csv', 'w');
fprintf(f1, 'point,loglik,logprior,logK,logpost_base,logpost_with_kernel,cprobp,cmap,crhopinf,epinf,cprobw,kappa_kimball,FT_pinf_peak,FT_y_peak\n');
f2 = fopen('twomode_irfs.csv', 'w'); fprintf(f2, 'point,var,h,irf,target,target_sd_kernel\n');
vn = {'y','pinfobs','robs'};
smo = orig(strcmp(ftn, 'em'));                     % FT Figure 11: MP shock std of the original mode for both modes
for p = 1:size(P,1)
    r = evalpoint(P{p,2}, C, tg, smo);
    fprintf(f1, '%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f,%.5f,%.5f\n', P{p,1}, r.LL, r.lnp, r.lk, r.LL + r.lnp, ...
            r.LL + r.lnp + r.lk, r.par.cprobp, r.par.cmap, r.par.crhopinf, r.par.epinf, r.par.cprobw, r.kap, r.ftpi, r.fty);
    for v = 1:3
        for h = 1:H
            fprintf(f2, '%s,%s,%d,%.6f,%.6f,%.6f\n', P{p,1}, vn{v}, h, r.irf(v,h), tg.irf_var_mean(v,h), max(tg.irf_var_std(v,h)/3, 0.02));
        end
    end
    fprintf('[point] %-28s LL %9.3f lnp %8.3f logK %9.3f | post %9.3f +K %9.3f | thp %.3f map %.3f kap %.4f | FT pinf %.4f y %.4f\n', ...
            P{p,1}, r.LL, r.lnp, r.lk, r.LL + r.lnp, r.LL + r.lnp + r.lk, r.par.cprobp, r.par.cmap, r.kap, r.ftpi, r.fty);
end
fclose(f1); fclose(f2);
fprintf('==TWOMODE DONE==\n');
end

function C = ctx()
global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info
C = struct('M', M_, 'o', options_, 'oo', oo_, 'ep', estim_params_, 'bt', bayestopt_, 'ds', dataset_, 'di', dataset_info);
C.o.prior_restrictions.status = 0;                % kernel-free objective; the kernel is evaluated separately
C.B = prior_bounds(bayestopt_, options_.prior_trunc);
end

function x = mapx(m, names)
mn = cellstr(m.parameter_names); x = zeros(numel(names),1);
for i = 1:numel(names), j = find(strcmp(mn, names{i})); assert(numel(j) == 1, 'missing %s', names{i}); x(i) = m.xparam1(j); end
end

function r = evalpoint(x, C, tg, smo)
if nargin < 4, smo = []; end
fval = dsge_likelihood(x, C.ds, C.di, C.o, C.M, C.ep, C.bt, C.B, C.oo.dr, C.oo.steady_state, C.oo.exo_steady_state, C.oo.exo_det_steady_state);
r.lnp = priordens(x, C.bt.pshape, C.bt.p6, C.bt.p7, C.bt.p3, C.bt.p4);
r.LL = -fval - r.lnp;
M = set_all_parameters(x, C.ep, C.M);
[dr, info] = resol(0, M, C.o, C.oo.dr, C.oo.steady_state, C.oo.exo_steady_state, C.oo.exo_det_steady_state);
assert(info(1) == 0, 'solution failed');
r.lk = Smets_Wouters_2007_45_irf_s66t_prior_restrictions(M, dr, C.oo.steady_state, C.oo.exo_steady_state, C.oo.exo_det_steady_state, C.o, [], []);
pn = cellstr(M.param_names); gp = @(n) M.params(find(strcmp(pn, n), 1));
for n = {'cprobp','cmap','crhopinf','cprobw','cfc'}, r.par.(n{1}) = gp(n{1}); end
r.par.epinf = sqrt(M.Sigma_e(strcmp(M.exo_names, 'epinf'), strcmp(M.exo_names, 'epinf')));
tp = r.par.cprobp; r.kap = (1 - 0.99*tp)*(1 - tp)/tp / ((r.par.cfc - 1)*10 + 1);
% IRFs as in the kernel (normalised to 25bp), and FT-style (shock std SMO, unnormalised)
io = cellfun(@(v) find(strcmp(M.endo_names, v)), {'y','pinfobs','robs'}); ie = find(strcmp(M.exo_names, 'em'));
k2 = dr.kstate(find(dr.kstate(:,2) <= M.maximum_lag + 1), [1 2]); sv = k2(:,1);
H = tg.H; R = zeros(M.endo_nbr, H); R(:,1) = dr.ghu(:, ie);
for h = 2:H, R(:,h) = dr.ghx * R(sv, h-1); end
raw = zeros(3,H); for v = 1:3, raw(v,:) = R(dr.inv_order_var(io(v)), :); end
r.irf = raw * (0.25 / raw(3,1));
if isempty(smo), r.ftpi = NaN; r.fty = NaN;
else, ft = raw * smo; r.ftpi = min(ft(2,:)); r.fty = min(ft(1,:)); end
end
