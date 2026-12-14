function vix66_full_weights(nis)
% 2026-11-12: VIX column on the common 1966Q1-2025Q4 sample by importance sampling, for the posterior-mean table.
% Same logic as predlik_vix_weights.m (YADA eq. 12.62): the VIX posterior is the HF posterior times the VIX system prior
% (Smets_Wouters_2007_45_me_ext66t vs _vix_ext66, same model, priors, data and observables), so draws from the
% 1966Q1-2025Q4 HF posterior (s66final/draws_hf66_10k.csv) weighted by exp(log S(theta) + log W(theta)) are draws from
% the 1966Q1-2025Q4 VIX posterior. Kernel: Smets_Wouters_2007_45_vix_ext66_prior_restrictions (window 1988Q1-2023Q4).
% NIS draws evenly spaced; checkpoint every 25 draws (s66final/vix66_is_ckpt_<NIS>.mat). Output s66final/draws_vix66_is.csv.
if nargin < 1, nis = 3000; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare');
global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
fe = fileparts(mfilename('fullpath'));
here = fullfile(fe, '..', '..', '2_hf_mp_instruments', 'estimation'); cd(here);
if exist('logSPpriorval_vix_ext66.mat', 'file'), delete('logSPpriorval_vix_ext66.mat'); end
dynare('Smets_Wouters_2007_45_vix_ext66', '-DMC=0', 'noclearall', 'nolog');
fprintf('[vix66-is] nobs %d first_obs %d\n', options_.nobs, options_.first_obs);
names = regexprep(cellstr(bayestopt_.name), '^SE_', '');
T = readtable(fullfile(fe, 's66final', 'draws_hf66_10k.csv'), 'VariableNamingRule', 'preserve');
idx = round(linspace(1, height(T), nis)); T = T(idx,:);
X = zeros(nis, numel(names));
for k = 1:numel(names), X(:,k) = T.(names{k}); end
ck = fullfile(fe, 's66final', sprintf('vix66_is_ckpt_%d.mat', nis));
logw = nan(nis,1); s0 = 1; t0 = tic;
if exist(ck, 'file')
    c = load(ck); assert(isequal(c.idx, idx)); logw = c.logw; s0 = c.s + 1;
    fprintf('[vix66-is] resuming at draw %d of %d\n', s0, nis);
end
for s = s0:nis
    M_ = set_all_parameters(X(s,:)', estim_params_, M_);
    [oo_.dr, info] = resol(0, M_, options_, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    if info(1) ~= 0, continue; end
    try
        logw(s) = Smets_Wouters_2007_45_vix_ext66_prior_restrictions(M_, oo_.dr, oo_.dr.ys, oo_.exo_steady_state, ...
                      oo_.exo_det_steady_state, options_, dataset_, dataset_info);
    catch err
        fprintf('[vix66-is] draw %d: %s\n', s, err.message);
    end
    if mod(s,25) == 0 || s == 1
        save(ck, 'logw', 's', 'idx');
        fprintf('[vix66-is] %d/%d (%.0fs) last logw %.3f\n', s, nis, toc(t0), logw(s));
    end
end
ok = isfinite(logw); w = exp(logw(ok) - max(logw(ok)));
fprintf('==VIX66IS== %d of %d weights finite; ESS %.1f; largest weight share %.3f; logw sd %.3f\n', ...
        sum(ok), nis, sum(w)^2/sum(w.^2), max(w)/sum(w), std(logw(ok)));
T.logw = logw; T = T(ok,:);
writetable(T, fullfile(fe, 's66final', 'draws_vix66_is.csv'));
fprintf('==VIX66IS DONE==\n');
end
