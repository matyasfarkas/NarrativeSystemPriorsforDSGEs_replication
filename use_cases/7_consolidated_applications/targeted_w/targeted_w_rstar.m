function targeted_w_rstar(nsel, tag)
% 2026-11-22: the normalizing weight the r* system prior would need (Table 2 column r*, kernel
% sw07_tvprstar_prior_restrictions.m: log K = -0.5 sum_t ((rstar_hat_t - m_t) / s_t)^2 on the smoothed natural-rate
% wedge, 1966Q1-2025Q2; estimated WITHOUT W). The smoothed path is linear in the simulated shocks, rstar_hat ~ N(0, C),
% so W = E[K] has the closed form log W = -0.5 log det(I + S^-1 C) - 0.5 m' (S + C)^-1 m, S = diag(s_t^2).
% C from one pass of the Dynare smoother (vec_smoother_h1.m) over the unit-shock responses, two initial conditions:
% 100-quarter burn-in from the steady state (as the VIX kernel's simulations) and the stationary distribution.
% Checks: smoothed rstar on the actual data against DsgeSmoother; the kernel value against the production file; for the
% first theta, C against 2,000 simulated data sets smoothed by DsgeSmoother (simult_ + DsgeSmoother, as sim_func), and
% the closed form against Monte Carlo on subsets of 1, 2 and 4 quarters. Output: targeted_w_rstar.csv.
if nargin < 1, nsel = 200; end
if nargin < 2, tag = ''; end
maxNumCompThreads(3);
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
here_tw = fileparts(mfilename('fullpath')); addpath(here_tw);
fe = fullfile(here_tw, '..', 'fit_eval'); el = fullfile(here_tw, '..', '..', '6_extended_elb'); cd(el);
dynare('sw07_tvprstar_est_s66t_f66', '-DMC=0', '-DCOVA=0', '-DMH=0', '-DNB=1', '-DJS=0.2', 'noclearall', 'nolog');
names = regexprep(cellstr(bayestopt_.name), '^SE_', '');
Tb = readtable(fullfile(fe, 's66final', 'p6_2026-10-30', 'stageC', 'draws_rstar66_10k.csv'), 'VariableNamingRule', 'preserve');
X = zeros(height(Tb), numel(names)); for k = 1:numel(names), X(:, k) = Tb.(names{k}); end
sel = round(linspace(1, height(Tb), nsel));
Ex = load(fullfile(el, 'rstar_external.mat')); Mm_ = load(fullfile(el, 'rstar_dynare_meta.mat')); rws = options_.first_obs + (0:dataset_.nobs - 1);   % as the kernel's fallback
dts = Mm_.dates_raw(rws, 1) + (Mm_.dates_raw(rws, 2) - 1)/4;
cov_t = []; m = []; s = [];
for t = 1:numel(dts)
    j = find(abs(Ex.dt(:) - dts(t)) < 0.01, 1);
    if ~isempty(j), cov_t(end+1) = t; m(end+1) = Ex.target_q(j); s(end+1) = Ex.sd_q(j); end %#ok<AGROW>
end
m = m(:); s = s(:); nc = numel(cov_t); S2 = diag(s.^2);
fprintf('[tw-rstar] %d anchored quarters (%.2f..%.2f); kernel sd %.3f..%.3f\n', nc, dts(cov_t(1)), dts(cov_t(end)), min(s), max(s));
nb = 100; rows = {};
for ii = 1:numel(sel)
    q = sel(ii); t0 = tic;
    M_ = set_all_parameters(X(q, :)', estim_params_, M_);
    [oo_.dr, info] = resol(0, M_, options_, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    if info(1) ~= 0, fprintf('[tw-rstar] draw %d: resol info %d\n', q, info(1)); continue; end
    xparam1 = get_all_parameters(estim_params_, M_);
    [dsSP, diSP, ~, ~, MSP, optSP, ooSP0] = dynare_estimation_init({'rstar'}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
    ooSP = evaluate_smoother(xparam1, {'rstar'}, MSP, ooSP0, optSP, bayestopt_, estim_params_);
    S = DsgeSmoother_ss(xparam1, dsSP.nobs, transpose(dsSP.data), diSP.missing.aindex, diSP.missing.state, MSP, ooSP, optSP, bayestopt_, estim_params_);
    smpl = numel(S.data_index); pp = size(S.Z, 1); mm = size(S.T, 1); ne = MSP.exo_nbr;
    [~, ah] = vec_smoother_h1(S, reshape(S.data1, pp, smpl, 1), 1, 1:mm);
    rs_act = ooSP.SmoothedVariables.rstar(:);
    [rdiff, ir] = min(max(abs(ah(:, 1:numel(rs_act))' - rs_act), [], 1));        % row of rstar in the restricted vector
    logK = -0.5*sum(((rs_act(cov_t) - m)./s).^2);
    logK_prod = sw07_tvprstar_prior_restrictions(MSP, ooSP.dr, ooSP.dr.ys, ooSP.exo_steady_state, ooSP.exo_det_steady_state, optSP, dataset_, dataset_info);
    % C with a burn-in of nb quarters from the steady state
    Lc = chol(MSP.Sigma_e, 'lower'); Rk = zeros(mm, ne, nb + smpl); Rk(:, :, 1) = S.R*Lc';
    for k = 2:(nb + smpl), Rk(:, :, k) = S.T*Rk(:, :, k - 1); end
    G = zeros(pp, smpl, ne*(nb + smpl));
    for k = 1:(nb + smpl)
        for t = max(1, k - nb):smpl, G(:, t, (k - 1)*ne + (1:ne)) = reshape(S.Z*Rk(:, :, t + nb - k + 1), pp, 1, ne); end
    end
    [~, ag] = vec_smoother_h1(S, G, 1, ir); Mb = reshape(ag(1, cov_t, :), nc, []); Cb = Mb*Mb';
    % C from the stationary distribution: shocks from quarter 1 on plus x_0 ~ N(0, Pinf_stat)
    Pst = S.R*S.Q*S.R'; Ak = S.T; for it = 1:40, Pst = Pst + Ak*Pst*Ak'; Ak = Ak*Ak; end
    [U0, D0] = eig((Pst + Pst')/2); F0 = U0*diag(sqrt(max(diag(D0), 0)));
    G0 = zeros(pp, smpl, ne*smpl + mm); xk = S.T*F0;
    for t = 1:smpl, G0(:, t, ne*smpl + (1:mm)) = reshape(S.Z*xk, pp, 1, mm); xk = S.T*xk; end
    for k = 1:smpl
        for t = k:smpl, G0(:, t, (k - 1)*ne + (1:ne)) = reshape(S.Z*Rk(:, :, t - k + 1), pp, 1, ne); end
    end
    [~, a0] = vec_smoother_h1(S, G0, 1, ir); M0 = reshape(a0(1, cov_t, :), nc, []); C0 = M0*M0';
    cf = @(C) -0.5*(2*sum(log(diag(chol(eye(nc) + diag(1./s)*C*diag(1./s)))))) - 0.5*(m'*((S2 + C)\m));
    logW_b = cf((Cb + Cb')/2); logW_0 = cf((C0 + C0')/2); tt = toc(t0);
    chk = NaN(1, 6);
    if ii == 1                                                                % brute-force checks at the first theta
        Msave = M_; Osave = oo_; Psave = options_; M_ = MSP; oo_ = ooSP; options_ = optSP;
        nsim = 2000; R = zeros(nc, nsim); [~, iv] = ismember(dsSP.name, cellstr(MSP.endo_names)); mask = isnan(dsSP.data);
        rsd = RandStream('mt19937ar', 'Seed', 7); t1 = tic;
        for d = 1:nsim
            e0 = randn(rsd, nb + smpl, ne);
            ysim = simult_(MSP, optSP, ooSP.dr.ys, ooSP.dr, e0*Lc, optSP.order);
            ysim = ysim(:, end - smpl + 1:end); ys = ysim(iv, :).'; ys(mask) = NaN;
            al = DsgeSmoother(xparam1, smpl, ys', diSP.missing.aindex, diSP.missing.state, M_, oo_, options_, bayestopt_, estim_params_);
            R(:, d) = al(ir, cov_t)';
            if d == 1, chk(6) = max(abs(R(:, 1) - Mb*reshape(e0', [], 1))); end      % same shocks through the linear map
        end
        M_ = Msave; oo_ = Osave; options_ = Psave;
        Ce = cov(R'); se_diag = sqrt(2/nsim)*diag(Cb);                        % sampling sd of a variance estimate
        chk(1) = max(abs(diag(Ce) - diag(Cb))./se_diag);                         % worst z-score of the variances
        chk(2) = norm(Ce - Cb, 'fro')/norm(Cb, 'fro');
        rsm = RandStream('mt19937ar', 'Seed', 8);
        for jj = 1:3                                                             % closed form vs MC on 1, 2, 4 quarters
            ks = round(linspace(1, nc, 2^(jj - 1))); Cs = Cb(ks, ks); Ls = chol((Cs + Cs')/2, 'lower');
            Rd = Ls*randn(rsm, numel(ks), 1e6); lk = -0.5*sum(((Rd - m(ks))./s(ks)).^2, 1);
            mc = max(lk) + log(mean(exp(lk - max(lk))));
            cfs = -sum(log(diag(chol(eye(numel(ks)) + diag(1./s(ks))*Cs*diag(1./s(ks)))))) - 0.5*(m(ks)'*((diag(s(ks).^2) + Cs)\m(ks)));
            chk(2 + jj) = mc - cfs;
        end
        fprintf('[tw-rstar] brute force (2,000 data sets, %.0fs): worst variance z %.2f, rel. Frobenius error of C %.3f; MC - closed form on 1/2/4 quarters %.4f %.4f %.4f; same shocks, linear map vs DsgeSmoother %.1e\n', toc(t1), chk);
    end
    rows(end+1, :) = {q, rdiff, logK, logK_prod, logW_b, logW_0, sqrt(mean(diag(Cb))), chk(1), chk(2), chk(3), chk(4), chk(5), chk(6), tt}; %#ok<AGROW>
    fprintf('[tw-rstar] draw %d (%d/%d): rstar diff %.1e | log K %.3f (production %.3f) | log W burn-in %.3f stationary %.3f | sd rstar_hat %.3f | %.1fs\n', ...
            q, ii, numel(sel), rdiff, logK, logK_prod, logW_b, logW_0, sqrt(mean(diag(Cb))), tt);
    if mod(ii, 25) == 0 || ii == numel(sel)
        writetable(cell2table(rows, 'VariableNames', {'draw', 'rstar_diff', 'logK', 'logK_prod', 'logW_burnin', 'logW_stationary', ...
            'sd_rstar_hat', 'chk_var_z', 'chk_frob', 'chk_mc1', 'chk_mc2', 'chk_mc4', 'chk_sameshocks', 'sec'}), fullfile(here_tw, ['targeted_w_rstar' tag '.csv']));
    end
end
fprintf('==TW RSTAR DONE==\n');
end
