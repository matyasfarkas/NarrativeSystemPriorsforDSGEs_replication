function log_prior_val = Gali_2015_sp_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
% PARAMETER-DEPENDENT SYSTEM PRIOR: slope of the NK Phillips Curve
% kappa ~ N(0.03, 0.02^2)
%
% Since kappa = f(theta, betta, alppha, epsilon, siggma, varphi) depends
% only on parameters (not on shocks), S = K (Proposition 1 in the paper).
% No normalization weight needed.
%
% Based on Johannes Pfeifer's Gali_2015_prior_restrictions.m
% Copyright © 2021-2023 Dynare Team (GPL v3+)

% Read parameters by name
NumberOfParameters = M_.param_nbr;
for ii = 1:NumberOfParameters
  paramname = M_.param_names{ii};
  eval([paramname ' = M_.params(' int2str(ii) ');']);
end

% Compute PC slope (composite parameter)
Omega  = (1-alppha)/(1-alppha+alppha*epsilon);
lambda = (1-theta)*(1-betta*theta)/theta*Omega;
kappa  = lambda*(siggma+(varphi+alppha)/(1-alppha));

% Normal prior on kappa
prior_mean = 0.03;
prior_std  = 0.02;
log_prior_val = log(normpdf(kappa, prior_mean, prior_std));
