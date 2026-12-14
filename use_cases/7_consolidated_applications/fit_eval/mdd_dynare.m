function mdd_dynare(job, only)
% 2026-11-17: log marginal data density for the Dynare columns of Table nsp_applications, from each run's own MCMC files
% (x2, logpo2 of <name>_mh<k>_blck<b>.mat; first half of every chain dropped), with the same Geweke (1999) modified
% harmonic mean as 6_extended_elb/compute_mdd.jl (truncated normal at the posterior mean and covariance, p = 0.1..0.9,
% reported at p = 0.5; at most 20,000 pooled draws, evenly thinned).
%   job = 'mhm' : Published (sw07_published_mc6_p04, original SW07 data 1966-2004), IRF, HF (both metropolis folders, the
%                 one matching draws_hf66_10k.csv is used), r* (sw07_tvprstar_est_s66t_f66). Prints the posterior mean of
%                 cprobp in the MCMC files and in the draw file behind the table, as a provenance check.
%   job = 'zirf': log Z of the IRF prior, Z = E_pi0[K_irf] over N prior draws (Dynare prior, prior_trunc of the run,
%                 draws that solve), with K_irf the run's own prior_restrictions function. The IRF log MDD is the MHM
%                 of the Dynare kernel (which contains log K_irf) minus log Z.
% Output: s66final/mdd_dynare_<col>.csv (p, logmdd) and s66final/mdd_zirf.csv.
if nargin < 1, job = 'mhm'; end
if nargin < 2, only = {}; end
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); config('dynare'); dynare_config;
here = fileparts(mfilename('fullpath')); U = fullfile(here, '..', '..'); S = fullfile(here, 's66final');
P6 = fullfile(S, 'p6_2026-10-30'); st = fullfile(P6, 'stageC');
irfdir = fullfile(U, '1_irf_matching', 'step2_estimate_sw07_with_irf_prior');
if strcmp(job, 'zirf')
    N = 50000; name = 'Smets_Wouters_2007_45_irf_s66t_f66';
    cd(irfdir);
    r = load(fullfile(irfdir, name, 'Output', [name '_results.mat']), 'M_', 'options_', 'oo_', 'bayestopt_', 'estim_params_');
    M_ = r.M_; options_ = r.options_; oo_ = r.oo_; bayestopt_ = r.bayestopt_; estim_params_ = r.estim_params_;
    rng(20261117); prior_draw(bayestopt_, options_.prior_trunc);
    lk = nan(N, 1); t0 = tic;
    for j = 1:N
        x = prior_draw(); M_ = set_all_parameters(x(:), estim_params_, M_);
        try
            [dr, info, M_.params] = resol(0, M_, options_, oo_.dr, oo_.dr.ys, oo_.exo_steady_state, oo_.exo_det_steady_state);
            if info(1) == 0
                lk(j) = feval([name '_prior_restrictions'], M_, dr, dr.ys, oo_.exo_steady_state, oo_.exo_det_steady_state, options_, [], []);
            end
        catch
        end
        if j == 200, fprintf('[zirf] first 200 draws: %d solve (%.0fs)\n', sum(isfinite(lk(1:j))), toc(t0)); end
        if mod(j, 5000) == 0, fprintf('[zirf] %d/%d (%.0fs), %d solve\n', j, N, toc(t0), sum(isfinite(lk(1:j)))); end
    end
    ok = isfinite(lk); m = max(lk(ok)); w = exp(lk(ok) - m);
    logZ = m + log(mean(w)); ess = sum(w)^2 / sum(w.^2);
    fprintf('[zirf] %d of %d prior draws solve; log Z %.3f; ESS of K %.1f\n', sum(ok), N, logZ, ess);
    fo = fopen(fullfile(S, 'mdd_zirf.csv'), 'w'); fprintf(fo, 'N,nsolve,logZ,ess\n%d,%d,%.6f,%.2f\n', N, sum(ok), logZ, ess); fclose(fo);
    disp('==ZIRF DONE=='); return
end
if strcmp(job, 'zmcmc')
    % log Z of the IRF prior by sampling the normalized target pi0*K_irf/Z with adaptive random-walk Metropolis (prior
    % and model solution only, no likelihood) and applying the same modified harmonic mean to it: the MHM of a kernel
    % k = pi0*K returns log of its integral, log Z. Start and initial proposal from the IRF posterior draws.
    name = 'Smets_Wouters_2007_45_irf_s66t_f66'; cd(irfdir);
    r = load(fullfile(irfdir, name, 'Output', [name '_results.mat']), 'M_', 'options_', 'oo_', 'bayestopt_', 'estim_params_');
    M_ = r.M_; options_ = r.options_; oo_ = r.oo_; b = r.bayestopt_; estim_params_ = r.estim_params_;
    nm = regexprep(b.name, '^SE_', ''); T = readtable(fullfile(st, 'draws_irf66_10k.csv'), 'VariableNamingRule', 'preserve');
    D = zeros(height(T), numel(nm)); for j = 1:numel(nm), D(:, j) = T.(nm{j}); end
    lk = @(x) zlogk(x, M_, options_, oo_, b, estim_params_, name);
    rng(20261119); NIT = 150000; NB = 50000; d = numel(nm);
    x = mean(D, 1)'; l = lk(x); C = cov(D) + 1e-8 * eye(d); s = 2.38^2 / d; Lc = chol(C, 'lower');
    X = zeros(NIT, d); Lv = zeros(NIT, 1); acc = 0; t0 = tic;
    for it = 1:NIT
        xp = x + sqrt(s) * (Lc * randn(d, 1)); lp = lk(xp);
        if log(rand) < lp - l, x = xp; l = lp; acc = acc + 1; end
        X(it, :) = x'; Lv(it) = l;
        if it <= NB && mod(it, 1000) == 0
            s = s * exp((acc / 1000) - 0.25); acc = 0;
            if it >= 10000, C = cov(X(it-9999:it, :)) + 1e-8 * eye(d); Lc = chol(C, 'lower'); end
        end
        if mod(it, 10000) == 0, fprintf('[zmcmc] it %d (%.0fs) log k %.2f scale %.3f\n', it, toc(t0), l, s); end
    end
    Xk = X(NB+1:end, :); Lk = Lv(NB+1:end); idx = round(linspace(1, size(Xk, 1), 20000));
    [ps, lz] = mhm(Xk, Xk(idx, :), Lk(idx));
    fprintf('[zmcmc] acceptance after burn-in %.3f; log Z at p=0.5: %.3f | range over p=0.1..0.9: %.3f to %.3f\n', ...
        mean(any(diff(Xk) ~= 0, 2)), lz(5), min(lz), max(lz));
    fo = fopen(fullfile(S, 'mdd_zirf_mcmc_v2.csv'), 'w'); fprintf(fo, 'p,logZ\n'); fprintf(fo, '%.1f,%.6f\n', [ps; lz]); fclose(fo);
    disp('==ZMCMC DONE=='); return
end
R = {'publ',  fullfile(U, '6_extended_elb', 'sw07_published_mc6_p04'), 'metropolis', 'sw07_published_mc6_p04', fullfile(st, 'draws_publ_10k.csv');
     'irf',   fullfile(irfdir, 'Smets_Wouters_2007_45_irf_s66t_f66'), 'metropolis', 'Smets_Wouters_2007_45_irf_s66t_f66', fullfile(st, 'draws_irf66_10k.csv');
     'hf',    fullfile(U, '2_hf_mp_instruments', 'estimation', 'Smets_Wouters_2007_45_me_ext66t_f66'), 'metropolis_p4', 'Smets_Wouters_2007_45_me_ext66t_f66', fullfile(P6, 'draws_hf66_10k.csv');
     'hf_m',  fullfile(U, '2_hf_mp_instruments', 'estimation', 'Smets_Wouters_2007_45_me_ext66t_f66'), 'metropolis', 'Smets_Wouters_2007_45_me_ext66t_f66', fullfile(P6, 'draws_hf66_10k.csv');
     'rstar', fullfile(U, '6_extended_elb', 'sw07_tvprstar_est_s66t_f66'), 'metropolis', 'sw07_tvprstar_est_s66t_f66', fullfile(P6, 'draws_rstar66_10k.csv')};
for i = 1:size(R, 1)
    if ~isempty(only) && ~any(strcmp(only, R{i,1})), continue; end
    d = fullfile(R{i,2}, R{i,3}); f = dir(fullfile(d, [R{i,4} '_mh*_blck*.mat']));
    tok = regexp({f.name}, '_mh(\d+)_blck(\d+)\.mat$', 'tokens', 'once'); k = cellfun(@(t) str2double(t{1}), tok); b = cellfun(@(t) str2double(t{2}), tok);
    X = []; L = [];
    for c = unique(b)
        xc = []; lc = [];
        for kk = sort(k(b == c))
            m = load(fullfile(d, sprintf('%s_mh%d_blck%d.mat', R{i,4}, kk, c)), 'x2', 'logpo2'); xc = [xc; m.x2]; lc = [lc; m.logpo2]; %#ok<AGROW>
        end
        h = floor(size(xc, 1) / 2); X = [X; xc(h+1:end, :)]; L = [L; lc(h+1:end)]; %#ok<AGROW>
    end
    rf = fullfile(R{i,2}, 'Output', [R{i,4} '_results.mat']);
    if isfile(rf), r = load(rf, 'bayestopt_'); nm = r.bayestopt_.name;
    else, r = load(fullfile(R{i,2}, 'Output', [R{i,4} '_mode.mat']), 'parameter_names'); nm = r.parameter_names; end
    ip = find(strcmp(nm, 'cprobp'));
    T = readtable(R{i,5}, 'VariableNamingRule', 'preserve');
    fprintf('[%s] %d chains, %d kept draws; mean cprobp: MCMC files %.4f, table draw file %.4f\n', R{i,1}, numel(unique(b)), size(X, 1), mean(X(:, ip)), mean(T.cprobp));
    idx = round(linspace(1, size(X, 1), min(20000, size(X, 1))));
    [ps, lm] = mhm(X, X(idx, :), L(idx));
    fo = fopen(fullfile(S, sprintf('mdd_dynare_%s.csv', R{i,1})), 'w'); fprintf(fo, 'p,logmdd\n'); fprintf(fo, '%.1f,%.6f\n', [ps; lm]); fclose(fo);
    fprintf('[MDD %s] log MDD at p=0.5: %.2f | range over p=0.1..0.9: %.2f to %.2f\n', R{i,1}, lm(5), min(lm), max(lm));
end
disp('==MDD DYNARE DONE==')
end

function v = zlogk(x, M_, options_, oo_, b, estim_params_, name)
% log of pi0(x) * K_irf(x): Dynare prior density (with its normalizing constants) plus the run's IRF kernel; -Inf if the
% model does not solve.
v = priordens(x, b.pshape, b.p6, b.p7, b.p3, b.p4, 1);   % initialization flag: without it the persistent index sets are empty and the density is 0
if ~isfinite(v), v = -Inf; return; end
try
    M_ = set_all_parameters(x, estim_params_, M_);
    [dr, info, M_.params] = resol(0, M_, options_, oo_.dr, oo_.dr.ys, oo_.exo_steady_state, oo_.exo_det_steady_state);
    if info(1) ~= 0, v = -Inf; return; end
    v = v + feval([name '_prior_restrictions'], M_, dr, dr.ys, oo_.exo_steady_state, oo_.exo_det_steady_state, options_, [], []);
catch
    v = -Inf;
end
end

function [ps, out] = mhm(X, Xs, lk)
mu = mean(X, 1); Sg = cov(X); Ci = inv(Sg); ld = 2 * sum(log(diag(chol(Sg)))); d = size(X, 2);
ps = 0.1:0.1:0.9; out = nan(size(ps));
for j = 1:numel(ps)
    c = chi2inv(ps(j), d); Z = Xs - mu; q = sum((Z * Ci) .* Z, 2); in = q <= c;
    v = -log(ps(j)) - 0.5 * d * log(2*pi) - 0.5 * ld - 0.5 * q(in) - lk(in);
    m = max(v); out(j) = -(m + log(sum(exp(v - m)) / size(Xs, 1)));
end
end
