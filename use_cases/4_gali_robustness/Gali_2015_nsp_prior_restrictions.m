function log_prior_val = Gali_2015_nsp_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
% SHOCK-DEPENDENT NARRATIVE SYSTEM PRIOR FOR GALI (2015) NK MODEL
% Robustness exercise for Farkas & Jakab (2026)
%
% Narrative restriction: the monetary policy shock (eps_nu) is the
% dominant driver of the interest rate (i) in the last 10 periods.
%
% Since the HVD depends on smoothed shocks (functions of both theta AND
% epsilon), the normalizing constant S != K (Proposition 2).
%
% MC normalization W(theta) is computed from the model's DGP: we draw
% shocks, compute HVD from the model's decision rules, and average the
% kernel evaluations. This gives W(theta) = E_eps[K(Psi(theta, eps))].

warning off;
global oo_ estim_params_ bayestopt_ dataset_ dataset_info

log_prior = 0;
endo_nbr = M_.endo_nbr;
nshocks  = M_.exo_nbr;

%% Step 1: Get smoothed shocks at current parameter values
xparam1_temp = get_all_parameters(estim_params_, M_);
var_list_ = char('yhat','pi','i');

[dataset_SP, dataset_infoSP, ~, ~, M_tempSP, options_tempSP, oo_temp_SP, ~, ~] = ...
    dynare_estimation_init(var_list_, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
initial_date = dataset_SP.firstdate;

[oo_tempSP, ~, ~, ~, Smoothed_Variables_deviation_from_mean, initial_date] = ...
    evaluate_smoother(xparam1_temp, var_list_, M_tempSP, oo_temp_SP, options_, bayestopt_, estim_params_);

dr = oo_tempSP.dr;
order_var     = dr.order_var;
inv_order_var = dr.inv_order_var;
A = dr.ghx;
B = dr.ghu;

gend = size(oo_tempSP.SmoothedShocks.(M_.exo_names{1}), 1);
epsilon = NaN(nshocks, gend);
for ii = 1:nshocks
    epsilon(ii,:) = oo_tempSP.SmoothedShocks.(M_.exo_names{ii});
end

%% Step 2: Compute HVD (historical shock decomposition)
z = zeros(endo_nbr, nshocks+2, gend);
z(:,end,:) = Smoothed_Variables_deviation_from_mean;
maximum_lag = M_.maximum_lag;
k2 = dr.kstate(find(dr.kstate(:,2) <= maximum_lag+1), [1 2]);
i_state = order_var(k2(:,1)) + (min(1,maximum_lag)+1-k2(:,2))*M_.endo_nbr;

for t = 1:gend
    if t > 1 && t <= maximum_lag+1
        lags = min(t-1, maximum_lag):-1:1;
    end
    if t > 1
        tempx = permute(z(:,1:nshocks,lags), [1 3 2]);
        m = min(t-1, maximum_lag);
        tempx = [reshape(tempx, endo_nbr*m, nshocks); zeros(endo_nbr*(maximum_lag-t+1), nshocks)];
        z(:,1:nshocks,t) = A(inv_order_var,:) * tempx(i_state,:);
        lags = lags + 1;
    end
    if t > 1
        z(:,1:nshocks,t) = z(:,1:nshocks,t) + B(inv_order_var,:) .* repmat(epsilon(:,t)', endo_nbr, 1);
    end
    z(:,nshocks+1,t) = z(:,nshocks+2,t) - sum(z(:,1:nshocks,t), 2);
end

%% Step 3: Evaluate narrative restriction
% Target window: last 10 periods of sample
T_target = (gend-9):gend;

% Find variable and shock indices
idxvar   = find(strcmp(M_tempSP.endo_names, 'i'));
idxshock = find(strcmp(M_tempSP.exo_names, 'eps_nu'));

% Monetary shock contribution to interest rate over target window
mp_contrib = sum(abs(squeeze(z(idxvar, idxshock, T_target))));
total_var  = sum(abs(squeeze(z(idxvar, end, T_target))));
if total_var < 1e-8
    total_var = 1.0;
end
mp_share = mp_contrib / total_var;

% Soft Normal prior: MP shock explains ~50% of interest rate variation
prior_mean  = 0.50;
prior_sigma = 0.25;
log_prior = log_prior + log(normpdf(mp_share, prior_mean, prior_sigma));

%% Step 4: Compute normalization weight W(theta) via Monte Carlo
% W(theta) = E_eps[ K(Psi(theta, eps)) ]
% Since HVD depends on eps, W(theta) != 1 in general.
%
% We compute W(theta) by drawing shocks from the model's DGP and
% computing HVD from the decision rules and known shocks. This is the
% correct expectation over the model's data-generating process.

if isfield(oo_, 'log_prior_minustemp')
    log_prior_minus1 = oo_.log_prior_minustemp.log_prior;
else
    oo_.log_prior_minustemp.log_prior = log_prior;
    log_prior_minus1 = 9999999;
end

if abs(log_prior_minus1 - log_prior) > 1e-5
    Simnum = 50;
    mp_shares_sim = NaN(1, Simnum);

    % Cholesky of shock covariance for drawing
    Sigma_chol = chol(M_tempSP.Sigma_e);

    for drawi = 1:Simnum
        % Draw random shocks from model's shock distribution
        eps_draw = randn(nshocks, gend);
        eps_draw = Sigma_chol' * eps_draw;  % nshocks x gend, correctly scaled

        % Compute HVD from known shocks using decision rules
        z_sim = zeros(endo_nbr, nshocks+2, gend);

        for t = 1:gend
            if t > 1 && t <= maximum_lag+1
                lags_s = min(t-1, maximum_lag):-1:1;
            end
            if t > 1
                tempx = permute(z_sim(:,1:nshocks,lags_s), [1 3 2]);
                m = min(t-1, maximum_lag);
                tempx = [reshape(tempx, endo_nbr*m, nshocks); zeros(endo_nbr*(maximum_lag-t+1), nshocks)];
                z_sim(:,1:nshocks,t) = A(inv_order_var,:) * tempx(i_state,:);
                lags_s = lags_s + 1;
            end
            % Add current period shock contribution
            z_sim(:,1:nshocks,t) = z_sim(:,1:nshocks,t) + B(inv_order_var,:) .* repmat(eps_draw(:,t)', endo_nbr, 1);
            z_sim(:,end,t) = sum(z_sim(:,1:nshocks,t), 2);  % total = sum of shocks
        end

        % Compute MP share for this draw
        mp_c = sum(abs(squeeze(z_sim(idxvar, idxshock, T_target))));
        tot_c = sum(abs(squeeze(z_sim(idxvar, end, T_target))));
        if tot_c < 1e-8, tot_c = 1.0; end
        mp_shares_sim(drawi) = mp_c / tot_c;
    end

    % logW(theta) = -log E_eps[ K(Psi | theta) ]
    kernel_vals = normpdf(mp_shares_sim, prior_mean, prior_sigma);
    kernel_vals(isnan(kernel_vals)) = 0;
    logSPweight = -log(mean(kernel_vals));

    oo_.log_prior_minustemp.log_prior   = log_prior;
    oo_.log_prior_minustemp.logSPweight = logSPweight;
else
    logSPweight = oo_.log_prior_minustemp.logSPweight;
end

log_prior_val = log_prior + logSPweight;

end
