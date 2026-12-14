function targeted_w_vix(mode, nchk)
% 2026-11-22: verification of a targeted estimator of the VIX normalizing weight W(theta) (Table 2 column VIX; kernel
% Smets_Wouters_2007_45_vix_ext66_prior_restrictions.m). The production W simulates 1,000 data sets of 240 quarters
% (100-quarter burn-in from the steady state, shocks only, missing pattern of the data), runs DsgeSmoother on each, and
% averages the kernel on the standardized smoothed policy shocks 1988Q1-2023Q4. The smoothed shocks are linear in the
% simulated shocks, x = M e with e ~ N(0, I), so the 141 valid smoothed shocks are N(0, M M') and can be drawn directly.
% M comes from one pass of the Dynare smoother over the unit-shock responses (vec_smoother_h1.m). At each theta:
%   emdiff  : max |smoothed em on the actual data, vec_smoother_h1 - DsgeSmoother (evaluate_smoother)|;
%   logS    : log kernel on the actual data (vec smoother), against the production value implied by logw;
%   logW_rep: W from the production random numbers (mrg32k3a seed 12345, substreams 1..1000) through the linear map:
%             reproduces the production W if the replica is exact (mode 'check' also runs sim_func's pipeline for draw 1);
%   logW_t  : targeted W with N = 1,000 and N = 100,000 fixed draws from N(0, M M') (seed 20261122), and the standard
%             error of the latter; logW_tme: same with the instrument's measurement error added to the simulated data.
% mode 'check': nchk evenly spaced draws of s66final/draws_vix66_is.csv (default 30) -> targeted_w_vix_check.csv.
% mode 'all'  : all 3,000 draws, targeted N = 100,000 only -> targeted_w_vix_all.csv.
if nargin < 1, mode = 'check'; end
if nargin < 2, nchk = 30; end
maxNumCompThreads(3);
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
here_tw = fileparts(mfilename('fullpath')); addpath(here_tw);
fe = fullfile(here_tw, '..', 'fit_eval');
est = fullfile(here_tw, '..', '..', '2_hf_mp_instruments', 'estimation'); cd(est);
if exist('logSPpriorval_vix_ext66.mat', 'file'), delete('logSPpriorval_vix_ext66.mat'); end
dynare('Smets_Wouters_2007_45_vix_ext66', '-DMC=0', 'noclearall', 'nolog');
names = regexprep(cellstr(bayestopt_.name), '^SE_', '');
Tb = readtable(fullfile(fe, 's66final', 'draws_vix66_is.csv'), 'VariableNamingRule', 'preserve');
X = zeros(height(Tb), numel(names)); for k = 1:numel(names), X(:, k) = Tb.(names{k}); end
logw_prod = Tb.logw;
if strcmp(mode, 'check'), sel = round(linspace(1, height(Tb), nchk)); elseif strcmp(mode, 'robust'), sel = [1 1500 3000]; else, sel = 1:height(Tb); end

% kernel ingredients, as in the prior-restriction file
T_start = 89; T_end = 232; n_sp = T_end - T_start + 1;
dd = load(fullfile(est, 'usmodel_data_hfext.mat'), 'emobs'); hf = dd.emobs(:); hfw = hf(74 + (T_start:T_end));
V = load(fullfile(est, '../../../data/hf_mp_shocks/quarterly_vix.mat'), 'quarterly_vix_normalized');
vix_by_row = ones(n_sp, 1); vix_by_row(9:end) = V.quarterly_vix_normalized(1:(n_sp - 8));
valid = ~isnan(hfw); mu = (hfw - mean(hfw(valid)))./std(hfw(valid)); mu = mu(valid); vixv = vix_by_row(valid);
nv = sum(valid); wrows = find(valid) + T_start - 1;                           % sample rows of the valid window quarters
stdz = @(Y) (Y - mean(Y, 1))./max(std(Y, 0, 1), 1e-10);
lme = @(a) max(a) + log(mean(exp(a - max(a))));
Z1k = randn(RandStream('mt19937ar', 'Seed', 20261122), nv, 1000);
rsI = RandStream('mt19937ar', 'Seed', 20261123); ZI = randn(rsI, nv, 100000); UI = rand(rsI, 1, 100000);
rsI2 = RandStream('mt19937ar', 'Seed', 20261124); ZI2 = randn(rsI2, nv, 100000); UI2 = rand(rsI2, 1, 100000);
nb = 100; nsim = 1000;
rob = {};
rows = {};
for ii = 1:numel(sel)
    s = sel(ii); t0 = tic;
    M_ = set_all_parameters(X(s, :)', estim_params_, M_);
    [oo_.dr, info] = resol(0, M_, options_, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    if info(1) ~= 0, fprintf('[tw-vix] draw %d: resol info %d\n', s, info(1)); continue; end
    xparam1 = get_all_parameters(estim_params_, M_);
    [dsSP, diSP, ~, ~, MSP, optSP, ooSP0] = dynare_estimation_init({'robs'}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
    ooSP = evaluate_smoother(xparam1, {'robs'}, MSP, ooSP0, optSP, bayestopt_, estim_params_);
    S = DsgeSmoother_ss(xparam1, dsSP.nobs, transpose(dsSP.data), diSP.missing.aindex, diSP.missing.state, MSP, ooSP, optSP, bayestopt_, estim_params_);
    iem = find(strcmp(cellstr(MSP.exo_names), 'em')); smpl = numel(S.data_index); pp = size(S.Z, 1); mm = size(S.T, 1); ne = MSP.exo_nbr;
    % (1) actual data
    eh = vec_smoother_h1(S, reshape(S.data1, pp, smpl, 1), iem, 1);
    emd = max(abs(eh(1, :)' - ooSP.SmoothedShocks.em(:)));
    x = eh(1, T_start:T_end)'; x = x(valid); x = (x - mean(x))./std(x);
    logS = logN_tv_var(x, mu, vixv, 1.0, 1.0);
    % (2) production random numbers through the linear map (mode check only)
    Lc = chol(MSP.Sigma_e, 'lower'); logW_rep = NaN; es = NaN(1, 1, 1);
    if strcmp(mode, 'check')
    Ysim = zeros(pp, smpl, nsim); xs = zeros(mm, nsim); E0 = zeros(nb + smpl, ne, nsim);
    for d = 1:nsim
        st = RandStream('mrg32k3a', 'Seed', 12345); st.Substream = d; E0(:, :, d) = randn(st, nb + smpl, ne);
    end
    for k = 1:(nb + smpl)
        xs = S.T*xs + S.R*(reshape(E0(k, :, :), ne, nsim)'*Lc)';
        if k > nb, Ysim(:, k - nb, :) = reshape(S.Z*xs, pp, 1, nsim); end
    end
    es = vec_smoother_h1(S, Ysim, iem, 1); Xs = reshape(es(1, T_start:T_end, :), n_sp, nsim); Xs = Xs(valid, :);
    logW_rep = lme(logN_tv_var_cols(stdz(Xs), mu, vixv, 1.0, 1.0)');
    end
    trep = toc(t0); t1 = tic;
    % (3) targeted: M from the unit-shock responses (shock j at simulation period k), Cov = M M'
    G = zeros(pp, smpl, ne*(nb + smpl)); Pk = S.R*Lc'; Rk = zeros(mm, ne, nb + smpl); Rk(:, :, 1) = Pk;
    for k = 2:(nb + smpl), Rk(:, :, k) = S.T*Rk(:, :, k - 1); end
    for k = 1:(nb + smpl)                                                  % shock date k affects kept quarters t >= k - nb
        for t = max(1, k - nb):smpl
            G(:, t, (k - 1)*ne + (1:ne)) = reshape(S.Z*Rk(:, :, t + nb - k + 1), pp, 1, ne);
        end
    end
    eg = vec_smoother_h1(S, G, iem, 1); Mm = reshape(eg(1, wrows, :), nv, []);
    C = Mm*Mm'; C = (C + C')/2; Lw = chol(C, 'lower');
    lp1k = logN_tv_var_cols(stdz(Lw*Z1k), mu, vixv, 1.0, 1.0); logW_t1k = lme(lp1k(:));      % plain MC, 1,000 draws
    [logW_is, se_is, ess_is] = is_w(C, mu, vixv, ZI, UI, 1.2, 0.05);                       % targeted importance sampling
    tt = toc(t1);
    if strcmp(mode, 'robust')                                                 % proposals x 10 batches of 1e5 new draws
        PR = [1.2 0.05; 1.5 0.05; 2.0 0.05; 1.5 0.2; 3.0 0.1];
        for pr = 1:size(PR, 1)
            lb = zeros(10, 1); eb = zeros(10, 1);
            for b = 1:10
                rb = RandStream('mt19937ar', 'Seed', 1000*pr + b); [lb(b), ~, eb(b)] = is_w(C, mu, vixv, randn(rb, nv, 1e5), rand(rb, 1, 1e5), PR(pr, 1), PR(pr, 2));
            end
            l1m = max(lb) + log(mean(exp(lb - max(lb)))); sb_ = std(exp(lb - l1m))/sqrt(10);
            rob(end+1, :) = {s, PR(pr, 1), PR(pr, 2), min(lb), max(lb), l1m, sb_, mean(eb)}; %#ok<AGROW>
            writetable(cell2table(rob, 'VariableNames', {'draw', 'infl', 'alpha', 'logW_batch_min', 'logW_batch_max', 'logW_1e6', 'se_batch', 'ess_per_1e5'}), fullfile(here_tw, 'targeted_w_vix_robust.csv'));
            fprintf('[tw-vix-robust] draw %d proposal infl %.1f alpha %.2f: log W per 1e5 batch min %.3f max %.3f | 1e6 pooled %.4f (batch se %.4f) | mean ESS per batch %.0f\n', s, PR(pr, 1), PR(pr, 2), min(lb), max(lb), l1m, sb_, mean(eb));
        end
        continue
    end
    logW_is2 = NaN; se_is2 = NaN; mk = NaN(1, 4);
    if strcmp(mode, 'check')
        [logW_is2, se_is2] = is_w(C, mu, vixv, ZI2, UI2, 1.5, 0.05);                      % second proposal, new draws
        mk = [mean(lp1k), std(lp1k), NaN, NaN];
        if isfinite(logW_rep), lps = logN_tv_var_cols(stdz(Xs), mu, vixv, 1.0, 1.0); mk(3:4) = [mean(lps), std(lps)]; end
    end
    % (4) with the measurement error of the observables (M_.H) in the simulated data
    hme = sqrt(diag(S.H)); obsme = find(hme > 0); Gm = zeros(pp, smpl, numel(obsme)*smpl); c = 0;
    for i = obsme', for t = 1:smpl, c = c + 1; Gm(i, t, c) = hme(i); end, end
    egm = vec_smoother_h1(S, Gm, iem, 1); Mme = reshape(egm(1, wrows, :), nv, []);
    Cme = C + Mme*Mme'; Lme = chol((Cme + Cme')/2, 'lower');
    logW_tme = is_w((Cme + Cme')/2, mu, vixv, ZI, UI, 1.2, 0.05);
    % production pipeline for the first draw of the first theta (mode check): simult_ + DsgeSmoother, as sim_func
    simd = NaN;
    if strcmp(mode, 'check') && ii == 1
        Msave = M_; Osave = oo_; Psave = options_;
        M_ = MSP; oo_ = ooSP; options_ = optSP;
        st = RandStream('mrg32k3a', 'Seed', 12345); st.Substream = 1; e0 = randn(st, nb + smpl, ne);
        ysim = simult_(MSP, optSP, ooSP.dr.ys, ooSP.dr, e0*Lc, optSP.order); ysim = ysim(:, end - smpl + 1:end);
        [~, iv] = ismember(dsSP.name, cellstr(MSP.endo_names)); ys = ysim(iv, :).'; ys(isnan(dsSP.data)) = NaN;
        [~, innov] = DsgeSmoother(xparam1, smpl, ys', diSP.missing.aindex, diSP.missing.state, M_, oo_, options_, bayestopt_, estim_params_);
        simd = max(abs(innov(iem, :) - es(1, :, 1)));
        M_ = Msave; oo_ = Osave; options_ = Psave;
    end
    lwp = logw_prod(s);
    rows(end+1, :) = {s, lwp, emd, simd, logS, logS - lwp, logW_rep, logS - logW_rep - lwp, logW_t1k, logW_is, se_is, ess_is, logW_is2, se_is2, logW_tme, mk(1), mk(2), mk(3), mk(4), trep, tt}; %#ok<AGROW>
    fprintf('[tw-vix] %d (%d/%d) emdiff %.1e simdiff %.1e | logS %.4f | logW prod %.4f rep %.4f (rep-prod %.1e) | plain 1k %.3f | IS %.4f (se %.4f, ESS %.0f) IS2 %.4f (se %.4f) withME %.4f | logK mean/sd targeted %.2f/%.2f prod sims %.2f/%.2f | %.1fs %.1fs\n', ...
        s, ii, numel(sel), emd, simd, logS, logS - lwp, logW_rep, logS - logW_rep - lwp, logW_t1k, logW_is, se_is, ess_is, logW_is2, se_is2, logW_tme, mk, trep, tt);
    if mod(ii, 25) == 0 || ii == numel(sel), save_rows(rows, here_tw, mode); end
end
save_rows(rows, here_tw, mode);
fprintf('==TW VIX DONE==\n');
end

function save_rows(rows, here_tw, mode)
if isempty(rows), return; end
T = cell2table(rows, 'VariableNames', {'draw', 'logw_prod', 'emdiff', 'simdiff', 'logS', 'logW_prod_implied', 'logW_rep', ...
    'logw_rep_minus_prod', 'logW_plain1000', 'logW_is', 'se_is', 'ess_is', 'logW_is2', 'se_is2', 'logW_is_withME', 'logK_mean_t', 'logK_sd_t', 'logK_mean_prodsims', 'logK_sd_prodsims', 'sec_rep', 'sec_targeted'});
writetable(T, fullfile(here_tw, sprintf('targeted_w_vix_%s.csv', mode)));
end

function [lW, se, ess] = is_w(C, mu, vixv, Z, U, infl, alpha)
% Targeted importance sampling of W = E_{x ~ N(0, C)}[K(standardized x)]. Proposal: alpha N(0, C) + (1 - alpha) N(m, infl V),
% the Gaussian that combines N(0, C) with the kernel read as N(x / sb; mu, S), sb^2 = tr(C) / n, S = diag(kernel variances):
% V = (C^-1 + S^-1 / sb^2)^-1, m = V S^-1 mu / sb. The defensive component bounds the weights by K / alpha. Fixed Z, U
% (common random numbers). Returns log W, the standard error of log W and the effective sample size.
n = numel(mu); s2 = vixv/mean(vixv); sb = sqrt(trace(C)/n); Ci = inv(C);
V0 = inv(Ci + diag(1./s2)/sb^2); V0 = (V0 + V0')/2; m = V0*(mu./s2)/sb; V = infl*V0;
Lc = chol(C, 'lower'); Lv = chol(V, 'lower'); N = size(Z, 2); u = U < alpha;
X = zeros(n, N); X(:, u) = Lc*Z(:, u); X(:, ~u) = m + Lv*Z(:, ~u);
lp = lmvn(X, zeros(n, 1), Lc); lq1 = lmvn(X, m, Lv); mx = max(lp, lq1);
lq = mx + log(alpha*exp(lp - mx) + (1 - alpha)*exp(lq1 - mx));
lk = logN_tv_var_cols((X - mean(X, 1))./std(X, 0, 1), mu, vixv, 1.0, 1.0); lw = lp + lk(:) - lq;
w = exp(lw - max(lw)); lW = max(lw) + log(mean(w)); se = std(w)/sqrt(N)/mean(w); ess = sum(w)^2/sum(w.^2);
end
function l = lmvn(X, m, L)
Y = L\(X - m); l = -0.5*sum(Y.^2, 1)' - sum(log(diag(L))) - size(X, 1)/2*log(2*pi);
end
