function [etahat, alphahat] = vec_smoother_h1(S, Y, rows_eta, rows_alpha)
% 2026-11-22: the Kalman smoother of Dynare 6.3 (missing_DiffuseKalmanSmootherH1_Z, non-diffuse case Pinf = [], as used
% with lik_init = 1 or 2) applied to many data sets at once. The gains depend only on the missing pattern, not on the data,
% so the filter covariances are computed once and the means of all nc data sets are propagated as matrices.
% S: state space from DsgeSmoother_ss.m; Y: pp x smpl x nc demeaned data (entries outside S.data_index are ignored).
% Returns etahat(rows_eta, t, c) (smoothed shocks, Dynare etahat rows = M_.exo_names order) and alphahat(rows_alpha, t, c)
% (smoothed restricted state vector).
assert(isempty(S.Pinf), 'vec_smoother_h1: diffuse initialization not supported');
T = S.T; Z = S.Z; R = S.R; Q = S.Q; H = S.H; smpl = numel(S.data_index); mm = size(T, 1); nc = size(Y, 3);
QQ = R*Q*R'; QRt = Q*R';
P = S.Pstar; a = repmat(S.a_initial, 1, nc);
A = zeros(numel(rows_alpha), nc, smpl); PA = zeros(numel(rows_alpha), mm, smpl);
Lt = zeros(mm, mm, smpl); ZiFv = zeros(mm, nc, smpl);
for t = 1:smpl
    P = tril(P) + transpose(tril(P, -1));                    % as Dynare: P(:,:,t) made symmetric before use
    A(:, :, t) = a(rows_alpha, :); PA(:, :, t) = P(rows_alpha, :);
    di = S.data_index{t};
    if isempty(di)
        Lt(:, :, t) = T; a = T*a; P = T*P*T' + QQ;
    else
        ZZ = Z(di, :); v = reshape(Y(di, t, :), numel(di), nc) - ZZ*a;
        F = ZZ*P*ZZ' + H(di, di); sig = sqrt(diag(F));
        if any(diag(F) < S.kalman_tol) || rcond(F./(sig*sig')) < S.kalman_tol
            error('vec_smoother_h1: singular forecast-error variance at t = %d (Dynare would switch filter)', t);
        end
        iF = inv(F./(sig*sig'))./(sig*sig');
        PZI = P*ZZ'*iF; atil = a + PZI*v; K = T*PZI; L = T - K*ZZ;
        ZiFv(:, :, t) = ZZ'*(iF*v); Lt(:, :, t) = L;
        P = T*P*L' + QQ; a = T*atil;
    end
end
etahat = zeros(numel(rows_eta), smpl, nc); alphahat = zeros(numel(rows_alpha), smpl, nc);
r = zeros(mm, nc); QRe = QRt(rows_eta, :);
for t = smpl:-1:1
    r = ZiFv(:, :, t) + Lt(:, :, t)'*r;                      % r(:,t) of Dynare = r_{t-1} in DK (2012)
    etahat(:, t, :) = reshape(QRe*r, numel(rows_eta), 1, nc);
    alphahat(:, t, :) = reshape(A(:, :, t) + PA(:, :, t)*r, numel(rows_alpha), 1, nc);
end
end
