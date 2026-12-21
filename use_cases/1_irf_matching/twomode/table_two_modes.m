function table_two_modes()
% 2026-12-21: table of the two local modes of the Updated posterior on 1966Q1-2025Q4 (tab:two_modes, sec:identification),
% laid out as Table 7 of Farkas and Tatar (HMCPaper.tex, tab:SW07wHMCsmall1): structural parameters on the left, shock
% processes on the right. Modes: m66_from_upd66_mode.mat (first) and m66_from_second_mode_orig.mat (second), csminwel on
% tm_base66.mod (run_twomode66.m). Bottom rows: log likelihood, SW07 log prior, log posterior, kappa and SR12 from
% twomode66_points.csv. Writes table_two_modes.tex next to this file (pasted into sec4_applications.tex).
here = fileparts(mfilename('fullpath'));
A = load(fullfile(here, 'm66_from_upd66_mode.mat')); B = load(fullfile(here, 'm66_from_second_mode_orig.mat'));
nA = cellstr(A.parameter_names); nB = cellstr(B.parameter_names);
v = @(S, n, k) S.xparam1(strcmp(n, k));
m = @(x, d) regexprep(sprintf(sprintf('%%.%df', d), x), '^-(.*)', '$-$1$');   % minus sign in math mode
L = {'csadjcost', '$\varphi$'; 'csigma', '$\sigma_c$'; 'chabb', '$h$'; 'cprobw', '$\theta_w$'; 'csigl', '$\sigma_l$'; ...
     'cprobp', '$\theta_p$'; 'cindw', '$\iota_w$'; 'cindp', '$\iota_p$'; 'czcap', '$\psi$'; 'cfc', '$\phi_p$'; ...
     'crpi', '$r_{\pi}$'; 'crr', '$\rho$'; 'cry', '$r_y$'; 'crdy', '$r_{\Delta y}$'; 'constepinf', '$\bar{\pi}$'; ...
     'constebeta', '$\bar{\beta}$'; 'constelab', '$\bar{l}$'; 'ctrend', '$\bar{\gamma}$'};
R = {'calfa', '$\alpha$'; 'ea', '$\sigma_a$'; 'eb', '$\sigma_b$'; 'eg', '$\sigma_g$'; 'eqs', '$\sigma_I$'; 'em', '$\sigma_r$'; ...
     'epinf', '$\sigma_p$'; 'ew', '$\sigma_w$'; 'crhoa', '$\rho_a$'; 'crhob', '$\rho_b$'; 'crhog', '$\rho_g$'; ...
     'crhoqs', '$\rho_I$'; 'crhoms', '$\rho_r$'; 'crhopinf', '$\rho_p$'; 'crhow', '$\rho_w$'; 'cmap', '$\mu_p$'; ...
     'cmaw', '$\mu_w$'; 'cgy', '$\rho_{ga}$'};
assert(numel(unique([L(:,1); R(:,1)])) == 36 && all(ismember([L(:,1); R(:,1)], nA)) && all(ismember([L(:,1); R(:,1)], nB)));
P = readtable(fullfile(here, 'twomode66_points.csv'), 'TextType', 'string');
pA = P(P.point == "mode_from_upd66_mode", :); pB = P(P.point == "mode_from_second_mode_orig", :);
assert(abs(pA.cprobp - v(A, nA, 'cprobp')) < 1e-3 && abs(pB.cprobp - v(B, nB, 'cprobp')) < 1e-3);
f = fopen(fullfile(here, 'table_two_modes.tex'), 'w');
for i = 1:18
    fprintf(f, '\t\t\t%s & %s & %s & %s & %s & %s \\\\\n', L{i,2}, m(v(A, nA, L{i,1}), 2), m(v(B, nB, L{i,1}), 2), ...
            R{i,2}, m(v(A, nA, R{i,1}), 2), m(v(B, nB, R{i,1}), 2));
end
fprintf(f, '\t\t\t\\midrule\n');
fprintf(f, '\t\t\tLog likelihood & %s & %s & $\\kappa$ (Phillips-curve slope) & %.4f & %.4f \\\\\n', m(pA.loglik, 1), m(pB.loglik, 1), pA.kappa, pB.kappa);
fprintf(f, '\t\t\tLog prior & %s & %s & Sacrifice ratio & %.1f & %.1f \\\\\n', m(pA.logprior, 1), m(pB.logprior, 1), pA.sr12, pB.sr12);
fprintf(f, '\t\t\tLog posterior & %s & %s & & & \\\\\n', m(pA.logpost, 1), m(pB.logpost, 1));
fclose(f); type(fullfile(here, 'table_two_modes.tex'));
fprintf('==TABLE TWO MODES DONE==\n');
end
