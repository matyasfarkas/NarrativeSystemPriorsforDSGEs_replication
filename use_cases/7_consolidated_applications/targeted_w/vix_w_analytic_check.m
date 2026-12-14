function vix_w_analytic_check()
% 2026-11-22: a case of the VIX weight with a closed form, to test estimators of W. With x ~ N(0, I_n) and a constant
% kernel variance (s_t = 1), the standardized x is uniform on the sphere of radius sqrt(n-1) in the (n-1)-dimensional
% centred subspace, and K(z) = (2 pi)^(-n/2) exp(-(n-1) + z'mu), so
%   W = (2 pi)^(-n/2) exp(-(n-1)) E[exp(kappa cos phi)], kappa = n - 1, d = n - 1,
%   E[exp(kappa cos phi)] = Gamma(d/2) (kappa/2)^(1 - d/2) I_{d/2-1}(kappa)   (von Mises-Fisher normalizing constant).
% mu: the standardized HF instrument of the VIX kernel (141 valid quarters). Compares plain Monte Carlo (N = 1e3, 1e5,
% 1e6) and targeted importance sampling (tilted Gaussian proposal with a defensive prior component).
here_tw = fileparts(mfilename('fullpath'));
est = fullfile(here_tw, '..', '..', '2_hf_mp_instruments', 'estimation'); addpath(est);
dd = load(fullfile(est, 'usmodel_data_hfext.mat'), 'emobs'); hf = dd.emobs(:); hfw = hf(74 + (89:232));
valid = ~isnan(hfw); mu = (hfw - mean(hfw(valid)))./std(hfw(valid)); mu = mu(valid); n = numel(mu);
d = n - 1; kap = n - 1;
logW_exact = -n/2*log(2*pi) - (n - 1) + gammaln(d/2) + (1 - d/2)*log(kap/2) + log(besseli(d/2 - 1, kap, 1)) + kap;
fprintf('[vix-analytic] n = %d, exact log W = %.4f\n', n, logW_exact);
stdz = @(Y) (Y - mean(Y, 1))./std(Y, 0, 1);
lK = @(Z) logN_tv_var_cols(Z, mu, ones(n, 1), 1.0, 1.0);
lme = @(a) max(a) + log(mean(exp(a - max(a))));
rs = RandStream('mt19937ar', 'Seed', 1);
for N = [1e3 1e4 1e5 1e6]
    v = zeros(5, 1);
    for rep = 1:5
        lk = zeros(N, 1);
        for b = 1:ceil(N/1e5), idx = (b - 1)*1e5 + 1:min(N, b*1e5); lk(idx) = lK(stdz(randn(rs, n, numel(idx)))); end
        v(rep) = lme(lk);
    end
    fprintf('[vix-analytic] plain MC N = %7d: log W %s (exact %.4f)\n', N, sprintf('%.3f ', v), logW_exact);
end
% targeted IS: q = alpha N(0, C) + (1 - alpha) N(m, V), V = (C^-1 + S^-1/sb^2)^-1, m = V S^-1 mu / sb (C = I, S = I, sb = 1)
C = eye(n); S = eye(n); sb = 1;
for alpha = [0.05 0.2]
  for infl = [1 1.5]
    V = inv(inv(C) + inv(S)/sb^2)*infl; m = V*(S\mu)/sb/infl; Lv = chol(V, 'lower'); Lc = chol(C, 'lower');
    for N = [1e3 1e4 1e5]
        X = zeros(n, N); u = rand(rs, 1, N) < alpha; X(:, u) = Lc*randn(rs, n, sum(u)); X(:, ~u) = m + Lv*randn(rs, n, sum(~u));
        lp = lmvn(X, zeros(n, 1), Lc); lq1 = lmvn(X, m, Lv);
        lq = log(alpha*exp(lp - max(lp, lq1)) + (1 - alpha)*exp(lq1 - max(lp, lq1))) + max(lp, lq1);
        lw = lp + lK(stdz(X))' - lq; w = exp(lw - max(lw)); ess = sum(w)^2/sum(w.^2);
        fprintf('[vix-analytic] IS alpha %.2f infl %.1f N = %6d: log W %.4f (exact %.4f) se %.4f ESS %.0f\n', alpha, infl, N, lme(lw), logW_exact, std(w)/sqrt(N)/mean(w), ess);
    end
  end
end
end
function l = lmvn(X, m, L)
Y = L\(X - m); l = -0.5*sum(Y.^2, 1)' - sum(log(diag(L))) - size(X, 1)/2*log(2*pi);
end
