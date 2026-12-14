function log_prior_val = sw07_tvprstar_est_s66t_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
% Passthrough so the r* anchor kernel is ON for sw07_tvprstar_est_s66t (SPEC 2,
% anchor-ON estimation). Delegates to the validated sw07_tvprstar companion.
log_prior_val = sw07_tvprstar_prior_restrictions(M_, dr, endo_steady_state, exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info);
end
