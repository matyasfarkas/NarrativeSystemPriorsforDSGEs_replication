function targeted_w_vix_summary()
% 2026-11-22: consequences of the targeted W for the VIX column. Reads targeted_w_vix_all.csv (log S and the targeted
% log W by importance sampling at each of the 3,000 HF draws) and s66final/draws_vix66_is.csv (the production log
% weights, logw = log S - log W_production). VIX posterior = HF posterior reweighted by S / W. Reports the shift
% log W_targeted - log W_production across draws, the effective sample size of both weight sets, the change of each
% weighted posterior mean in weighted posterior sd, and the log MDD: VIX = HF + log mean(S / W), with HF the Dynare
% MHM at p = 0.5 (s66final/mdd_dynare_hf_m.csv). Output: targeted_w_vix_summary.csv.
here_tw = fileparts(mfilename('fullpath')); S6 = fullfile(here_tw, '..', 'fit_eval', 's66final');
A = readtable(fullfile(here_tw, 'targeted_w_vix_all.csv')); D = readtable(fullfile(S6, 'draws_vix66_is.csv'), 'VariableNamingRule', 'preserve');
assert(height(A) == height(D), 'targeted_w_vix_all.csv must cover all draws');
lwp = D.logw; lwt = A.logS - A.logW_is; dW = A.logW_is - (A.logS - lwp);
H = readtable(fullfile(S6, 'mdd_dynare_hf_m.csv')); hf = H.logmdd(abs(H.p - 0.5) < 1e-9);
lme = @(a) max(a) + log(mean(exp(a - max(a))));
wn = @(l) exp(l - max(l))/sum(exp(l - max(l)));
wp = wn(lwp); wt = wn(lwt); essp = 1/sum(wp.^2); esst = 1/sum(wt.^2);
P = D{:, 1:end-1}; nm = D.Properties.VariableNames(1:end-1);
mp = wp'*P; mt = wt'*P; sp = sqrt(wp'*(P - mp).^2); sh = (mt - mp)./sp; [mx, k] = max(abs(sh));
fprintf('[vix-sum] log W targeted - production: mean %.3f sd %.4f min %.3f max %.3f; IS se of targeted log W: max %.3f, min ESS %.0f\n', mean(dW), std(dW), min(dW), max(dW), max(A.se_is), min(A.ess_is));
fprintf('[vix-sum] ESS of the VIX weights: production %.1f, targeted %.1f (of %d)\n', essp, esst, numel(lwp));
fprintf('[vix-sum] largest change of a posterior mean: %.3f weighted sd (%s)\n', mx, nm{k});
fprintf('[vix-sum] log MDD: HF %.2f; VIX production %.2f (HF + %.3f); VIX targeted %.2f (HF + %.3f)\n', hf, hf + lme(lwp), lme(lwp), hf + lme(lwt), lme(lwt));
T = table(mean(dW), std(dW), min(dW), max(dW), max(A.se_is), min(A.ess_is), essp, esst, mx, string(nm{k}), hf, lme(lwp), lme(lwt), hf + lme(lwp), hf + lme(lwt), ...
    'VariableNames', {'dlogW_mean', 'dlogW_sd', 'dlogW_min', 'dlogW_max', 'se_is_max', 'ess_is_min', 'ess_weights_prod', 'ess_weights_targeted', ...
    'max_abs_mean_shift_sd', 'param_max_shift', 'logmdd_hf', 'log_mean_weight_prod', 'log_mean_weight_targeted', 'logmdd_vix_prod', 'logmdd_vix_targeted'});
writetable(T, fullfile(here_tw, 'targeted_w_vix_summary.csv'));
end
