function [LD, LK, lik, info1] = predlik_condlik(x, ctx)
% Conditional log densities for one parameter vector; the per-theta step of predlik_wcc.m
% (YADA logMargCondLikeDSGE.m on Dynare's restricted state space). CTX is built in predlik_wcc.m.
% Translation of YADA posterior/logMargCondLikeDSGE.m (A. Warne, (c) 2006-2020 ECB), GPL-3; see NOTICE_YADA.md.
% LD(o,h,k): ln L(y*_{t+h} | Y_t; theta) for origin t = T0+o-1, horizon h, subset k (NaN if t+h > nobs).
% LK(o):     ln p(y_{t+1} | Y_t; theta), all observables, t = T0+o-1 (used for reweighting).
% lik(t):    per-period log-likelihood contributions, t = 1..nobs (for the identity checks).
NO = size(ctx.Yraw,2) - ctx.T0; K = numel(ctx.sel);
LD = nan(NO, ctx.HMAX, K); LK = nan(1, NO); lik = [];
M_ = set_all_parameters(x, ctx.ep, ctx.M);
try
    [T, R, SS, info] = dynare_resolve(M_, ctx.opt, ctx.oo.dr, ctx.oo.steady_state, ctx.oo.exo_steady_state, ...
                                      ctx.oo.exo_det_steady_state, 'restrict');
catch
    info = -1;
end
info1 = info(1);
if info1 ~= 0, return; end
Z = ctx.bt.mf1; c = SS(ctx.bt.mfys);         % restricted state space, as dsge_likelihood
Y = ctx.Yraw - c;                                   % same demeaning as dsge_likelihood (prefilter=0)
RQR = R * M_.Sigma_e * R';
mm = size(T,1);
[lik, att, Ptt] = kfilter(Y, T, RQR, Z, zeros(mm,1), ctx.opt.Harvey_scale_factor * eye(mm), ctx.T0);
nobs = size(Y,2);
for o = 1:NO
    t = ctx.T0 + o - 1; a = att(:,o); P = Ptt(:,:,o);
    for h = 1:ctx.HMAX
        if t + h > nobs, break; end
        a = T * a; P = T * P * T' + RQR;               % xi_{t+h|t}, P_{t+h|t}
        yh = a(Z); Sy = P(Z,Z);                         % y_{t+h|t} - c and Sigma_{y,t+h|t} (no measurement error)
        for k = 1:K
            i = ctx.sel{k}; i = i(~isnan(Y(i, t+h)));
            if isempty(i), continue; end
            e = Y(i, t+h) - yh(i); Ss = Sy(i,i);
            LD(o,h,k) = -(numel(i)*log(2*pi) + logdet(Ss) + e' * (Ss \ e)) / 2;
        end
    end
    LK(o) = lik(t+1);
end
end

function [lik, att, Ptt] = kfilter(Y, T, RQR, Z, a, P, T0)
% Multivariate Kalman filter, missing values allowed (rows with NaN dropped period by period).
% Input a, P are a_{1|0}, P_{1|0}. Returns per-period log-likelihood contributions and the
% filtered state/covariance at t = T0..nobs-1.
[~, n] = size(Y); mm = numel(a);
lik = zeros(1,n); att = zeros(mm, n - T0); Ptt = zeros(mm, mm, n - T0);
for t = 1:n
    i = find(~isnan(Y(:,t)));
    if ~isempty(i)
        Zi = Z(i);
        v = Y(i,t) - a(Zi); F = P(Zi,Zi); F = (F + F')/2;
        PZ = P(:,Zi); Kg = PZ / F;
        lik(t) = -(numel(i)*log(2*pi) + logdet(F) + v' * (F \ v)) / 2;
        a = a + Kg * v; P = P - Kg * PZ'; P = (P + P')/2;
    end
    if t >= T0 && t < n, att(:, t-T0+1) = a; Ptt(:,:, t-T0+1) = P; end
    a = T * a; P = T * P * T' + RQR;
end
end

function d = logdet(A)
[Lc, p] = chol(A);
if p ~= 0, d = Inf; else, d = 2 * sum(log(diag(Lc))); end
end
