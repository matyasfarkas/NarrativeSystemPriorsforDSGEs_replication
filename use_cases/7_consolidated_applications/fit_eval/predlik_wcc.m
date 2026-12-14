function predlik_wcc(manifest, tag, nobs, subsets)
% h-step-ahead marginalized predictive likelihood (Warne, Coenen and Christoffel, 2013, ECB WP 1536;
% JAE 2017), ported to the Dynare fit evaluator (fit_eval.mod) on 2026-10-20.
%
% Source of the method: YADA 2020-10-06 (A. Warne, ECB; GPL-3), files
%   posterior/logMargCondLikeDSGE.m  -> conditional log density ln L(y*_{t+h}|Y_t; theta), manual eq. (12.63)
%   montecarlo/PredLikeMCI.m         -> MC (IS with g = posterior) estimator, eq. (12.62), and its
%   tools/NeweyWestCovMat.m             Newey-West numerical standard error (bandwidth floor(N^(1/2.01)))
% The code below re-implements those steps on Dynare's state space; it does not call YADA.
%
% For each parameter vector theta (manifest row: a point, or a file of posterior draws):
%   1. solve with dynare_resolve(...,'restrict'); draws that fail (info~=0, incl. BK) are DROPPED and
%      counted in n_failed (YADA instead substitutes the posterior-mode value; we do not)
%   2. Kalman filter through the last quarter (NOBS) with the same initialisation as dsge_likelihood under fit_eval.mod
%      (lik_init=2: a_{1|0}=0, P_{1|0}=Harvey_scale_factor*I, presample=4), storing xi_{t|t}, P_{t|t}
%      at each forecast origin and the per-period log-likelihood contributions
%   3. for origin t and h=1..H: xi <- F xi, P <- F P F' + B B' (no updating), and the Gaussian log
%      density of the selected observables at t+h, eq. (12.63) with selection matrix K
% Estimators written to the output:
%   plugin      one theta (a posterior mode / mean): ln L(y*_{t+h}|Y_t; theta)
%   mc          draws from p(theta|Y_T0), T0 = 2004Q4: log of the average of L(y*_{t+h}|Y_t; theta_s)
%               (weighted by exp(logw) when the draws file has a logw column: importance sampling, eq. 12.62).
%               This is WCC's estimator at t = T0. For t > T0 the parameter posterior is held at
%               p(theta|Y_T0) while the state is filtered through t (fixed-parameter forecaster).
%   mc_updated  same draws reweighted by L(y_{T0+1..t}|Y_T0; theta_s), the IS estimator of
%               p(y*_{t+h}|Y_t) proper (posterior updated to each origin). ESS of the weights reported.
% MANIFEST: CSV "column,kind,path" as in fit_eval_run.m (kind = point | draws; Dynare parameter names).
% Output, in the folder of MANIFEST: predlik_<TAG>_long.csv (one row per column x estimator x origin x h x subset) and
%         predlik_<TAG>_score.csv (sum and mean over origins of plugin and mc; mc_updated is in the long file
%         only, since for the Volcker posterior the weights degenerate within four quarters of 2004Q4).
% Translation of YADA code (A. Warne, Copyright 2006-2020 European Central Bank), distributed under the GNU
% General Public License v3 as derived work; see NOTICE_YADA.md. Translation: 2026 Z. Jakab & M. Farkas.

addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
here = fileparts(mfilename('fullpath')); cd(here);
% NOBS = last quarter of the evaluation window: 216 = 2019Q4 (default, pre-COVID), 236 = 2024Q4 (2026-10-22). 2020Q1-Q3
% are missing in usmodel_data_extended_covidmissing: no target there, and the filter skips them.
if nargin < 3, nobs = 216; end
NOBS = nobs;
T0 = 156;                   % first forecast origin 2004Q4 (= end of the 1966-2004 estimation sample)
HMAX = 8;                   % horizons 1..8 quarters
SUBSETS = {'all7', {'dy','dc','dinve','labobs','pinfobs','dw','robs'}; ...
           'pinf', {'pinfobs'}; ...
           'y_pi_r', {'dy','pinfobs','robs'}};
if nargin >= 4 && ~isempty(subsets), SUBSETS = subsets; end   % optional override (2026-11-01: per-observable scores)

eval(sprintf('dynare fit_eval -DNOBS=%d noclearall nolog', NOBS));
global M_ options_ oo_ bayestopt_ estim_params_ dataset_
assert(dataset_.nobs == NOBS && options_.first_obs == 75 && options_.presample == 4 && options_.lik_init == 2);
assert(isempty(estim_params_.var_endo) && isempty(estim_params_.corrx) && isempty(estim_params_.corrn));
dnames = [cellstr(M_.exo_names(estim_params_.var_exo(:,1))); cellstr(M_.param_names(estim_params_.param_vals(:,1)))];
assert(numel(dnames) == 36);
varobs = options_.varobs(:)';
sel = cell(size(SUBSETS,1),1);
for k = 1:size(SUBSETS,1)
    [ok, sel{k}] = ismember(SUBSETS{k,2}, varobs); assert(all(ok));
end
ctx = struct('M', M_, 'opt', options_, 'oo', oo_, 'bt', bayestopt_, 'ep', estim_params_, ...
             'Yraw', dataset_.data', 'T0', T0, 'HMAX', HMAX);
ctx.sel = sel;
qlab = @(i) sprintf('%dQ%d', 1966 + floor((i-1)/4), mod(i-1,4) + 1);   % sample index -> date
NO = NOBS - T0;             % origins T0 .. NOBS-1

man = readtable(manifest, 'Delimiter', ',', 'TextType', 'char');
od = fileparts(manifest);
fl = fopen(fullfile(od, sprintf('predlik_%s_long.csv', tag)), 'w');
fprintf(fl, 'column,estimator,origin,target,h,subset,logpl,nse,n_draws,n_failed,ess\n');
fs = fopen(fullfile(od, sprintf('predlik_%s_score.csv', tag)), 'w');
fprintf(fs, 'column,estimator,h,subset,n_origins,score_sum,score_mean,n_draws,n_failed,min_ess\n');
for j = 1:height(man)
    col = man.column{j};
    [X, lw0] = read_theta(man.path{j}, man.kind{j}, dnames);   % lw0: log importance weights (0 = posterior draws)
    S = size(X,1);
    LD = nan(S, NO, HMAX, numel(sel)); LK = nan(S, NO);
    fprintf('[predlik] %s: %d parameter vector(s)\n', col, S); tic;
    for s = 1:S
        [LD(s,:,:,:), LK(s,:)] = predlik_condlik(X(s,:)', ctx);
        if mod(s,500) == 0, fprintf('[predlik] %s draw %d/%d (%.0fs)\n', col, s, S, toc); end
    end
    % a draw has failed if a density is missing where the target exists (2020Q1-Q3 targets are missing in the data)
    ex = false(NO, HMAX, numel(sel));
    for o = 1:NO, for h = 1:HMAX, for k = 1:numel(sel)
        t = T0 + o - 1; ex(o,h,k) = t + h <= NOBS && any(~isnan(ctx.Yraw(sel{k}, t + h)));
    end, end, end
    ok = all(isfinite(reshape(LD(:,ex(:)'), S, []) ), 2); nf = sum(~ok);
    LD = LD(ok,:,:,:); LK = LK(ok,:); lw0 = lw0(ok); N = size(LD,1);
    fprintf('[predlik] %s: %d usable, %d failed (%.0fs)\n', col, N, nf, toc);
    if strcmp(man.kind{j}, 'point'), ests = {'plugin'}; else, ests = {'mc','mc_updated'}; end
    for e = 1:numel(ests)
        for k = 1:numel(sel)
            for h = 1:HMAX
                v = nan(NO,1); essmin = nan(NO,1);
                for o = 1:NO
                    t = T0 + o - 1; if t + h > NOBS, continue; end
                    l = LD(:,o,h,k);
                    switch ests{e}
                      case 'plugin', v(o) = l; se = NaN; ess = 1;
                      case 'mc', [v(o), se, ess] = mc_logmean(l, lw0);
                      case 'mc_updated'
                        lw = lw0 + sum(LK(:,1:o-1),2);    % + ln L(y_{T0+1..t} | Y_T0; theta_s); zero at t = T0
                        [v(o), se, ess] = mc_logmean(l, lw);
                    end
                    fprintf(fl, '%s,%s,%s,%s,%d,%s,%.6f,%.6f,%d,%d,%.1f\n', col, ests{e}, qlab(t), qlab(t+h), h, ...
                            SUBSETS{k,1}, v(o), se, N, nf, ess);
                    essmin(o) = ess;
                end
                m = ~isnan(v);
                if strcmp(ests{e}, 'mc_updated'), continue; end   % weights degenerate within a year (ESS in the long file)
                fprintf(fs, '%s,%s,%d,%s,%d,%.4f,%.6f,%d,%d,%.1f\n', col, ests{e}, h, SUBSETS{k,1}, sum(m), ...
                        sum(v(m)), mean(v(m)), N, nf, min(essmin(m)));
            end
        end
    end
end
fclose(fl); fclose(fs);
fprintf('==PREDLIK DONE== %s\n', tag);
end

% ---------------------------------------------------------------------------------------------
function [X, lw] = read_theta(p, kind, dnames)
% LW: column logw of a draws file (importance weights, e.g. predlik_vix_weights.m), else zeros
if strcmp(kind, 'point')
    t = readtable(p, 'Delimiter', ',', 'TextType', 'char', 'ReadVariableNames', false);
    X = zeros(1,36); lw = 0;
    for k = 1:36
        r = find(strcmp(t{:,1}, dnames{k})); assert(numel(r) == 1, 'parameter %s missing in %s', dnames{k}, p);
        X(k) = t{r,2};
    end
else
    t = readtable(p, 'Delimiter', ',', 'VariableNamingRule', 'preserve');
    X = zeros(height(t), 36);
    for k = 1:36, X(:,k) = t.(dnames{k}); end
    if ismember('logw', t.Properties.VariableNames), lw = t.logw; else, lw = zeros(height(t),1); end
end
end

function [lp, se, ess] = mc_logmean(l, lw)
% log of the (weighted) average of exp(l), as PredLikeMCI.m; weights exp(lw). Newey-West NSE with
% bandwidth floor(N^(1/2.01)) as NeweyWestCovMat.m, applied to the ratio-estimator linearisation
% w_s (L_s - p) / mean(w) (with equal weights this is YADA's formula).
N = numel(l);
w = exp(lw - max(lw)); w = w / mean(w);
ess = sum(w)^2 / sum(w.^2);
m = max(l); L = exp(l - m);
p = sum(w .* L) / N;
lp = log(p) + m;
z = w .* (L - p);
B = floor(N^(1/2.01));
z = z - mean(z);
lrv = z' * z / N;
for i = 1:B
    lrv = lrv + 2 * ((B + 1 - i) / (B + 1)) * (z(1+i:N)' * z(1:N-i)) / N;
end
se = sqrt(lrv / N) / p;
end
