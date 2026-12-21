function run_twomode66()
% 2026-12-14: identification diagnostic, Stage 2 (plan we-received-the-following-eager-hopcroft). The two SW07 modes of
% Farkas and Tatar on the CURRENT data: tm_base66.mod = tm_base.mod (Published model, SW07 priors, prior_trunc=0) on
% usmodel_data_extended_covidmissing, 1966Q1-2025Q4 (first_obs 75, nobs 240, presample 4), the sample of Table 2.
% csminwel (mode_compute=4, MaxIter 200, as run_twomode.m) from five starts: the Updated mode (upd66_mode.mat), the two
% modes found on the original 1966-2004 data (base_from_FT_{orig,alt}_point_mode.mat), and the posterior means of the IRF
% and E+I columns (flat and steep Phillips curve). At each start and each mode: log likelihood, SW07 log prior, IRF-kernel
% log density (parameter-only), kappa, SR12 (25 bp funds-rate impact, as sacrifice_ratio_v3.m), price and wage stickiness.
% Output: twomode66_points.csv, m66_from_<start>.mat (this folder). Run with matlab -batch, niced.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
here = fileparts(mfilename('fullpath')); cd(here);
addpath(fullfile(here, '..', 'step2_estimate_sw07_with_irf_prior'));          % the IRF kernel
global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info
E = '-DMH=0 -DNB=1 -DJS=0.2';
tg = load(fullfile(here, '..', 'output', 'hf_irfs.mat'), 'irf_var_mean', 'irf_var_std', 'H');
P66 = fullfile(here, '..', '..', '7_consolidated_applications', 'fit_eval', 's66final');

eval(sprintf('dynare tm_base66 -DMC=0 -DMF="upd66_mode" %s noclearall nolog', E));
assert(dataset_.nobs == 240 && options_.first_obs == 75 && options_.presample == 4);
C = ctx(); names = regexprep(cellstr(bayestopt_.name), '^SE_', '');
um = load('upd66_mode.mat'); r = evalpoint(mapx(um, names), C, tg);
fprintf('[check] Updated mode: file fval %.4f, here -(LL+lnprior) %.4f\n', um.fval, -(r.LL + r.lnp));

% starts from posterior means of the IRF and E+I columns (mode-file format)
for c = {{'irf66_mean', 'draws_irf66_10k.csv'}, {'ei66_mean', 'draws_ei66_full.csv'}}
    T = readtable(fullfile(P66, c{1}{2}), 'VariableNamingRule', 'preserve');
    xparam1 = zeros(numel(names), 1); for i = 1:numel(names), xparam1(i) = mean(T.(names{i})); end
    parameter_names = char(names); fval = NaN; %#ok<NASGU>
    save(sprintf('%s_start.mat', c{1}{1}), 'xparam1', 'parameter_names', 'fval');
end
starts = {'upd66_mode', 'upd66_mode'; 'publ_mode_orig', 'base_from_FT_orig_point_mode'; 'second_mode_orig', 'base_from_FT_alt_point_mode'; ...
          'irf66_mean', 'irf66_mean_start'; 'ei66_mean', 'ei66_mean_start'};
P = {};
for k = 1:size(starts, 1)
    m = load([starts{k,2} '.mat']); P(end+1,:) = {['start_' starts{k,1}], mapx(m, names)}; %#ok<AGROW>
    eval(sprintf('dynare tm_base66 -DMC=4 -DMF="%s" %s noclearall nolog', starts{k,2}, E));
    copyfile(fullfile('tm_base66', 'Output', 'tm_base66_mode.mat'), sprintf('m66_from_%s.mat', starts{k,1}));
    m = load(sprintf('m66_from_%s.mat', starts{k,1})); P(end+1,:) = {['mode_from_' starts{k,1}], mapx(m, names)}; %#ok<AGROW>
    C = ctx();
end
f1 = fopen('twomode66_points.csv', 'w');
fprintf(f1, 'point,loglik,logprior,logK,logpost,cprobp,cprobw,cfc,crpi,crr,kappa,sr12\n');
for p = 1:size(P,1)
    r = evalpoint(P{p,2}, C, tg);
    fprintf(f1, '%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f,%.3f\n', P{p,1}, r.LL, r.lnp, r.lk, r.LL + r.lnp, r.par.cprobp, ...
            r.par.cprobw, r.par.cfc, r.par.crpi, r.par.crr, r.kap, r.sr12);
    fprintf('[point66] %-26s LL %9.3f lnp %8.3f logK %9.3f post %9.3f | thp %.3f thw %.3f kap %.4f SR12 %.2f\n', P{p,1}, r.LL, r.lnp, ...
            r.lk, r.LL + r.lnp, r.par.cprobp, r.par.cprobw, r.kap, r.sr12);
end
fclose(f1); fprintf('==TWOMODE66 DONE==\n');
end

function C = ctx()
global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info
C = struct('M', M_, 'o', options_, 'oo', oo_, 'ep', estim_params_, 'bt', bayestopt_, 'ds', dataset_, 'di', dataset_info);
C.o.prior_restrictions.status = 0;
C.B = prior_bounds(bayestopt_, options_.prior_trunc);
end

function x = mapx(m, names)
mn = cellstr(m.parameter_names); x = zeros(numel(names),1);
for i = 1:numel(names), j = find(strcmp(mn, names{i})); assert(numel(j) == 1, 'missing %s', names{i}); x(i) = m.xparam1(j); end
end

function r = evalpoint(x, C, tg)
fval = dsge_likelihood(x, C.ds, C.di, C.o, C.M, C.ep, C.bt, C.B, C.oo.dr, C.oo.steady_state, C.oo.exo_steady_state, C.oo.exo_det_steady_state);
r.lnp = priordens(x, C.bt.pshape, C.bt.p6, C.bt.p7, C.bt.p3, C.bt.p4);
r.LL = -fval - r.lnp;
M = set_all_parameters(x, C.ep, C.M);
[dr, info] = resol(0, M, C.o, C.oo.dr, C.oo.steady_state, C.oo.exo_steady_state, C.oo.exo_det_steady_state);
assert(info(1) == 0, 'solution failed');
r.lk = Smets_Wouters_2007_45_irf_s66t_prior_restrictions(M, dr, C.oo.steady_state, C.oo.exo_steady_state, C.oo.exo_det_steady_state, C.o, [], []);
pn = cellstr(M.param_names); gp = @(n) M.params(find(strcmp(pn, n), 1));
for n = {'cprobp','cprobw','cfc','crpi','crr'}, r.par.(n{1}) = gp(n{1}); end
tp = r.par.cprobp; r.kap = (1 - 0.99*tp)*(1 - tp)/tp / ((r.par.cfc - 1)*10 + 1);
io = cellfun(@(v) find(strcmp(M.endo_names, v)), {'y','pinfobs','robs'}); ie = find(strcmp(M.exo_names, 'em'));
k2 = dr.kstate(find(dr.kstate(:,2) <= M.maximum_lag + 1), [1 2]); sv = k2(:,1);
H = max(tg.H, 12); R = zeros(M.endo_nbr, H); R(:,1) = dr.ghu(:, ie);
for h = 2:H, R(:,h) = dr.ghx * R(sv, h-1); end
raw = zeros(3,H); for v = 1:3, raw(v,:) = R(dr.inv_order_var(io(v)), :); end
irf = raw * (0.25 / raw(3,1));
r.sr12 = sum(-irf(1, 1:12)) / 4 / sum(-irf(2, 1:12));
end
