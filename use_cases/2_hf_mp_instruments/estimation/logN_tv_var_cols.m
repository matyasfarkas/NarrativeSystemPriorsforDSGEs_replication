function logpdf = logN_tv_var_cols(X, mu, vix_series, s2_base, beta)
% LOGN_TV_VAR_COLS Vectorized time-varying normal log-density for W(θ) computation
%
% Computes log-densities for multiple simulated shock sequences simultaneously.
% Used in Monte Carlo computation of normalization weight W(θ).
%
% INPUTS:
%   X           - (T x N) matrix of N simulated shock sequences
%                 Each column is one simulation: X(:,n) ~ p(ε | θ)
%   mu          - (T x 1) mean (HF-MP shock observations)
%   vix_series  - (T x 1) VIX values aligned with sample
%   s2_base     - scalar, baseline prior variance σ²_base
%   beta        - scalar, VIX elasticity parameter (default: 1)
%
% OUTPUT:
%   logpdf      - (1 x N) row vector of log-densities
%                 logpdf(n) = log p(X(:,n) | mu, VIX, σ²_base, β)
%
% FORMULA:
%   For each simulation n:
%     σ²_t = σ²_base · (VIX_t / mean(VIX))^β
%     log p(X(:,n)) = -0.5 · ∑_t [log(2π·σ²_t) + (X_tn - mu_t)² / σ²_t]
%
% USAGE IN W(θ) COMPUTATION:
%   % Draw N simulations from prior
%   eps_sims = randn(T, N);  % Standard normal
%   eps_sims = eps_sims * chol(Sigma_e);  % Scale by shock covariance
%
%   % Compute time-varying prior densities
%   logpdf = logN_tv_var_cols(eps_sims, hf_shocks, vix, s2_base, beta);
%
%   % Monte Carlo estimate of W(θ)
%   W_theta = mean(exp(logpdf));
%   log_W = log(W_theta);  % or use logmeanexp for stability
%
% VECTORIZATION:
%   This function is optimized for large N (e.g., N=1000 Monte Carlo draws).
%   All operations use implicit expansion to avoid loops.
%
% EXAMPLE:
%   T = 60;  % Time periods
%   N = 1000;  % Monte Carlo simulations
%   X = randn(T, N);
%   mu = zeros(T, 1);
%   vix = ones(T, 1) + 0.1*randn(T, 1);  % Time-varying VIX
%   s2_base = 1.0;
%   beta = 1.0;
%   logpdf = logN_tv_var_cols(X, mu, vix, s2_base, beta);
%   % logpdf is (1 x 1000)
%
% See also: logN_tv_var, logmeanexp
%
% Copyright 2026 Z. Jakab and M. Farkas

%% Input validation

if nargin < 5
    beta = 1.0;  % Default: linear scaling
end

[T, N] = size(X);

% Check dimensions
if length(mu) ~= T
    error('logN_tv_var_cols:DimensionMismatch', ...
          'mu must have length T=%d (rows of X)', T);
end
if length(vix_series) ~= T
    error('logN_tv_var_cols:DimensionMismatch', ...
          'vix_series must have length T=%d (rows of X)', T);
end

% Check for valid inputs
if s2_base <= 0
    error('logN_tv_var_cols:InvalidVariance', ...
          's2_base must be positive, got %.4f', s2_base);
end
if any(vix_series <= 0)
    error('logN_tv_var_cols:InvalidVIX', ...
          'VIX values must be positive');
end

%% Compute time-varying variance

% Normalize VIX by its mean
vix_mean = mean(vix_series);
vix_ratio = vix_series / vix_mean;  % (T x 1)

% Time-varying variance: σ²_t = σ²_base · (VIX_t / mean(VIX))^β
s2_t = s2_base * (vix_ratio .^ beta);  % (T x 1)

%% Compute residuals

% Residuals: (T x N) - (T x 1) → (T x N) via implicit expansion
R = X - mu;  % MATLAB automatically expands mu to match X

%% Compute log-density for each column

% Quadratic form: (r_tn / σ_t)² for each (t,n)
% s2_t is (T x 1), R is (T x N)
% Element-wise division broadcasts s2_t across columns
quad = (R .^ 2) ./ s2_t;  % (T x N)

% Log determinant term: ∑_t log(2π·σ²_t)
% This is constant across all simulations
log_det_total = sum(log(2 * pi * s2_t));  % scalar

% Log-density for each simulation (column)
% Sum quadratic terms over time (rows), keep separate for each simulation (column)
logpdf = -0.5 * (log_det_total + sum(quad, 1));  % (1 x N)

%% Numerical stability check

% Replace any non-finite values with -Inf
logpdf(~isfinite(logpdf)) = -Inf;

if any(~isfinite(logpdf))
    n_bad = sum(~isfinite(logpdf));
    warning('logN_tv_var_cols:NonFiniteDensities', ...
            '%d/%d log-densities are non-finite', n_bad, N);
end

end
