function lp = logN_tv_var(x, mu, vix_series, s2_base, beta)
% LOGN_TV_VAR Time-varying normal log-density for NSP with VIX-weighted variance
%
% Computes log-density of multivariate normal with time-varying variance:
%   σ²_t = σ²_base · (VIX_t / mean(VIX))^β
%
% INPUTS:
%   x           - (T x 1) observed series (smoothed shocks ε̂_t from DSGE)
%   mu          - (T x 1) mean series (typically HF-MP shock observations)
%   vix_series  - (T x 1) VIX values aligned with sample period
%   s2_base     - scalar, baseline prior variance σ²_base
%   beta        - scalar, VIX elasticity parameter (default: 1)
%
% OUTPUT:
%   lp          - scalar, log-density log p(x | mu, VIX, σ²_base, β)
%
% FORMULA:
%   σ²_t = σ²_base · (VIX_t / mean(VIX))^β
%
%   log p(x) = ∑_t log N(x_t; mu_t, σ²_t)
%            = -0.5 · ∑_t [log(2π·σ²_t) + (x_t - mu_t)² / σ²_t]
%
% INTERPRETATION:
%   - β > 0: Higher VIX → larger variance → less weight on HF information
%   - β = 1: Linear scaling (default)
%   - β < 1: Sublinear relationship
%   - β > 1: Superlinear relationship
%
% EXAMPLE:
%   % Constant VIX should match time-independent case
%   T = 60;
%   x = randn(T, 1);
%   mu = zeros(T, 1);
%   vix = ones(T, 1);  % Constant VIX → constant variance
%   s2 = 1.0;
%   beta = 1.0;
%   lp = logN_tv_var(x, mu, vix, s2, beta);
%
% See also: logN_tv_var_cols, logN_iid_samevar
%
% Copyright 2026 Z. Jakab and M. Farkas

%% Input validation

if nargin < 5
    beta = 1.0;  % Default: linear scaling
end

T = length(x);

% Check dimensions
if length(mu) ~= T
    error('logN_tv_var:DimensionMismatch', ...
          'x and mu must have same length (T=%d)', T);
end
if length(vix_series) ~= T
    error('logN_tv_var:DimensionMismatch', ...
          'vix_series must have same length as x (T=%d)', T);
end

% Check for valid inputs
if s2_base <= 0
    error('logN_tv_var:InvalidVariance', ...
          's2_base must be positive, got %.4f', s2_base);
end
if any(vix_series <= 0)
    error('logN_tv_var:InvalidVIX', ...
          'VIX values must be positive');
end

%% Compute time-varying variance

% Normalize VIX by its mean
vix_mean = mean(vix_series);
vix_ratio = vix_series / vix_mean;  % (T x 1)

% Time-varying variance: σ²_t = σ²_base · (VIX_t / mean(VIX))^β
s2_t = s2_base * (vix_ratio .^ beta);  % (T x 1)

%% Compute log-density

% Residuals
residuals = x - mu;  % (T x 1)

% Quadratic term: (x_t - mu_t)² / σ²_t for each t
quad_term = (residuals .^ 2) ./ s2_t;  % (T x 1)

% Log determinant term: log(2π·σ²_t) for each t
log_det = log(2 * pi * s2_t);  % (T x 1)

% Sum over time periods
lp = -0.5 * sum(log_det + quad_term);

%% Numerical stability check

if ~isfinite(lp)
    warning('logN_tv_var:NonFiniteDensity', ...
            'Non-finite log-density computed, returning -Inf');
    lp = -Inf;
end

end
