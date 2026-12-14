function predlik_check(pointfile, ll156_ref)
% Identity checks for predlik_condlik.m (2026-10-20) at the parameter point POINTFILE ("name,value").
% (a) own Kalman filter vs Dynare dsge_likelihood on the same fit_eval.mod set-up:
%       sum of own per-period log-likelihoods over 1966Q1+presample .. 2019Q4  vs  dsge_likelihood (nobs=216)
%       and over .. 2004Q4 vs LL156_REF (fit_eval_run(156,...) output, a separate Dynare run)
% (b) YADA manual eq. (12.61): ln p(y*_{t+h}|Y_t; theta) = ln L(Y_t, y*_{t+h}) - ln L(Y_t), where the
%     augmented sample sets y_{t+1..t+h-1} and the non-selected entries of y_{t+h} to missing.
%     The right-hand side is computed with Dynare's missing-observations Kalman filter (dsge_likelihood).
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
here = fileparts(mfilename('fullpath')); cd(here);
dynare fit_eval -DNOBS=216 noclearall nolog
global M_ options_ oo_ bayestopt_ estim_params_ dataset_ dataset_info
dnames = [cellstr(M_.exo_names(estim_params_.var_exo(:,1))); cellstr(M_.param_names(estim_params_.param_vals(:,1)))];
t = readtable(pointfile, 'Delimiter', ',', 'TextType', 'char', 'ReadVariableNames', false);
x = zeros(36,1); for k = 1:36, x(k) = t{strcmp(t{:,1}, dnames{k}), 2}; end
varobs = options_.varobs(:)';
subsets = {'all7', {'dy','dc','dinve','labobs','pinfobs','dw','robs'}; 'pinf', {'pinfobs'}; 'y_pi_r', {'dy','pinfobs','robs'}};
ctx = struct('M', M_, 'opt', options_, 'oo', oo_, 'bt', bayestopt_, 'ep', estim_params_, ...
             'Yraw', dataset_.data', 'T0', 156, 'HMAX', 8);
ctx.sel = cell(3,1); for k = 1:3, [~, ctx.sel{k}] = ismember(subsets{k,2}, varobs); end
[LD, ~, lik, info] = predlik_condlik(x, ctx); assert(info == 0);

pb = prior_bounds(bayestopt_, options_.prior_trunc);
Y0 = dataset_.data; d1 = dataset_.dates(1); nm = dataset_.name;
lp = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
    function ll = dyn_ll(Ydat)
        ds = dseries(Ydat, d1, nm); di = dataset_info;
        if any(isnan(Ydat(:)))
            di.missing.state = 1;
            [di.missing.aindex, di.missing.number_of_observations, di.missing.no_more_missing_observations, ...
             di.missing.vindex] = describe_missing_data(Ydat);
        end
        fv = dsge_likelihood(x, ds, di, options_, M_, estim_params_, bayestopt_, pb, oo_.dr, ...
                             oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        ll = -fv - lp;
    end
fprintf('\n==PREDLIK CHECK== %s\n', pointfile);
own216 = sum(lik(5:216)); dyn216 = dyn_ll(Y0);
fprintf('(a) loglik 1966Q1-2019Q4: own %.6f  dynare %.6f  diff %.2e\n', own216, dyn216, own216 - dyn216);
own156 = sum(lik(5:156));
fprintf('(a) loglik 1966Q1-2004Q4: own %.6f  fit_eval_run(156) %.4f  diff %.2e\n', own156, ll156_ref, own156 - ll156_ref);
trip = [156 1 1; 156 4 2; 156 8 3; 190 2 1; 200 8 2; 207 5 1; 215 1 3];
for r = 1:size(trip,1)
    tt = trip(r,1); h = trip(r,2); k = trip(r,3); i = ctx.sel{k};
    Yt = Y0; Yt(tt+1:end, :) = NaN;
    Ya = Yt; Ya(tt+h, i) = Y0(tt+h, i);
    rhs = dyn_ll(Ya) - dyn_ll(Yt); lhs = LD(tt - 156 + 1, h, k);
    fprintf('(b) t=%d h=%d %-6s  forecast loop %.8f  dynare L(aug)-L(Y_t) %.8f  diff %.2e\n', tt, h, subsets{k,1}, lhs, rhs, lhs - rhs);
end
fprintf('==PREDLIK CHECK END==\n');
end
