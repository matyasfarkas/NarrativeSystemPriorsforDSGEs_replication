function T = assemble_table2_mdd(logdir, texfile)
% assemble_table2_mdd.m (2026-11-19): the eleven log-MDD entries of Table 2 (tab:nsp_applications), assembled from
% saved intermediate files only (no estimation, no simulation), each printed next to the value in the paper.
% It replaces the console-only and hand steps of the November runs:
%   * the prior-switch corrections of mdd_prior_switch.m / mdd_prior_switch_ai.m (Julia prior -> Dynare SW07 prior),
%     recomputed here with the same formula from the saved mdd_prior_switch_<col>.csv exports;
%   * VIX = HF + log of the mean importance weight (the "+8.804"), from the saved weights;
%   * E+I: the CSV value used the provisional 5,000-draw log Z of the impulse-response kernel; the paper uses the
%     50,000-draw log Z. Both are parsed from the compute_mdd.jl logs (the "-0.071").
%
%   T = assemble_table2_mdd()                    uses the shipped logs in logs_sd_pt/
%   T = assemble_table2_mdd(logdir)              folder with mdd_uee.log (5,000-draw log Z) and mdd_z50k.log (50,000)
%   T = assemble_table2_mdd(logdir, texfile)     also parses the printed row from sec4_applications.tex
%
% Inputs (all saved files; p = 0.5 truncation of the modified harmonic mean throughout):
%   fit_eval/s66final/mdd_dynare_{publ,irf,hf_m,rstar}.csv     Dynare MHM (mdd_dynare.m 'mhm')
%   fit_eval/s66final/mdd_zirf_mcmc_v2.csv                     log Z of the IRF kernel under the prior (mdd_dynare.m 'zmcmc')
%   fit_eval/s66final/vix66_is_ckpt_3000.mat (logw)            VIX importance weights (vix66_full_weights.m)
%   6_extended_elb/mdd_s66_{upd,elb,ei,sd,ai}.csv              Julia MHM under the Julia prior (compute_mdd.jl, ai_postprocess.jl)
%   6_extended_elb/mdd_prior_switch_{upd,elb,ei,sd,ai}.csv     2,000 draws with log pi_J (mdd_prior_switch_export.jl, ai_postprocess.jl)
%   6_extended_elb/sw07_updated_s66r_f66/Output/sw07_updated_s66r_f66_results.mat   bayestopt_ (Dynare SW07 prior)
% Needs Dynare 6.3 for priordens. Output: table2_mdd_assembled.csv in this folder.
%
% AI-G: the paper's entry is Updated + log E_Upd[S/W] = 0.22 from 8_ai_prior/estimation/bf_gfc.jl, which prints the
% value to the console only. It is assembled only if 8_ai_prior/estimation/bf_gfc_logESW.csv exists (written by the
% wrapper bf_gfc_save.jl, which runs bf_gfc.jl unchanged and saves the value); otherwise it is reported as missing,
% together with the direct route (MHM of the AI-G draws + prior switch) that the table note quotes as -1358.4.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..')); config('dynare'); dynare_config;
here = fileparts(mfilename('fullpath'));
S66 = fullfile(here, '..', '7_consolidated_applications', 'fit_eval', 's66final');
if nargin < 1 || isempty(logdir), logdir = fullfile(here, 'logs_sd_pt'); end
if nargin < 2, texfile = ''; end

at05 = @(f, col) local_at05(f, col);
% Dynare columns
publ  = at05(fullfile(S66, 'mdd_dynare_publ.csv'), 'logmdd');
irfm  = at05(fullfile(S66, 'mdd_dynare_irf.csv'), 'logmdd');
logZi = at05(fullfile(S66, 'mdd_zirf_mcmc_v2.csv'), 'logZ');
hf    = at05(fullfile(S66, 'mdd_dynare_hf_m.csv'), 'logmdd');
rstar = at05(fullfile(S66, 'mdd_dynare_rstar.csv'), 'logmdd');
ck = load(fullfile(S66, 'vix66_is_ckpt_3000.mat'), 'logw'); lw = ck.logw(isfinite(ck.logw));
vixw = lme(lw);
% Julia columns: MHM under the Julia prior
J = struct();
for c = {'upd', 'elb', 'ei', 'sd', 'ai'}, J.(c{1}) = at05(fullfile(here, sprintf('mdd_s66_%s.csv', c{1})), 'logmdd'); end
% prior switch (formula of mdd_prior_switch.m: d = log pi_J - log pi_D; Updated draws come from the Dynare posterior,
% the others from the Julia posterior)
r = load(fullfile(here, 'sw07_updated_s66r_f66', 'Output', 'sw07_updated_s66r_f66_results.mat'), 'bayestopt_'); b = r.bayestopt_;
nm = regexprep(b.name, '^SE_', '');
SW = struct(); SWd = struct();
for c = {'upd', 'elb', 'ei', 'sd', 'ai'}
    X = readtable(fullfile(here, sprintf('mdd_prior_switch_%s.csv', c{1})));
    P = zeros(height(X), numel(nm)); for j = 1:numel(nm), P(:, j) = X.(nm{j}); end
    lpD = zeros(height(X), 1);
    for i = 1:height(X), lpD(i) = priordens(P(i, :)', b.pshape, b.p6, b.p7, b.p3, b.p4, 1); end
    d = X.lpJ - lpD;
    if strcmp(c{1}, 'upd'), SW.(c{1}) = -lme(d); else, SW.(c{1}) = lme(-d); end
    SWd.(c{1}) = [height(X), mean(d(isfinite(d))), std(d(isfinite(d)))];
end
% E+I log Z: provisional (5,000 prior draws) in the CSV value, final (50,000) in the paper
z5  = local_logZ(fullfile(logdir, 'mdd_uee.log'));
z50 = local_logZ(fullfile(logdir, 'mdd_z50k.log'));

upd = J.upd + SW.upd;
col = {'Publ'; 'Updated'; 'IRF'; 'HF'; 'VIX'; 'r*'; 'ELB'; 'E+I'; 'S/D'; 'AI-V'; 'AI-G'};
base = [publ; J.upd; irfm; hf; hf; rstar; J.elb; J.ei; J.sd; upd; upd];
cz   = [0; 0; -logZi; 0; 0; 0; 0; -(z50 - z5); 0; 0; 0];
csw  = [0; SW.upd; 0; 0; 0; 0; SW.elb; SW.ei; SW.sd; 0; 0];
aif = fullfile(here, '..', '8_ai_prior', 'estimation', 'bf_gfc_logESW.csv');   % written by bf_gfc_save.jl, if run
if isfile(aif), A = readtable(aif); aiw = A.logESW(1); else, aiw = NaN; end
cot  = [0; 0; 0; 0; vixw; 0; 0; 0; 0; log(4); aiw];
val  = base + cz + csw + cot;
note = {'Dynare MHM'; 'Julia MHM + prior switch'; 'Dynare MHM - log Z (zmcmc)'; 'Dynare MHM'; ...
        sprintf('HF + log mean importance weight (%d weights)', numel(lw)); 'Dynare MHM'; 'Julia MHM + prior switch'; ...
        sprintf('Julia MHM - (log Z 50k %.3f - log Z 5k %.3f) + prior switch', z50, z5); 'Julia MHM + prior switch'; ...
        'Updated + log 4'; ''};
if isnan(aiw), note{11} = 'NOT ASSEMBLED: needs log E_Upd[S/W] from bf_gfc.jl (console only; run bf_gfc_save.jl to store it)';
else, note{11} = 'Updated + log E_Upd[S/W] from 8_ai_prior/estimation/bf_gfc_logESW.csv'; end
paper = nan(11, 1);
if ~isempty(texfile), paper = local_paper_row(texfile); end
aigd = J.ai + SW.ai;

fprintf('\nTable 2, log marginal data density (p = 0.5)\n');
fprintf('%-8s %10s %8s %8s %8s %10s %8s %8s  %s\n', 'column', 'base', 'logZ', 'switch', 'other', 'assembled', 'rounded', 'paper', 'how');
for k = 1:11
    if isnan(val(k)), vs = '       n/a'; rs = '     n/a'; else, vs = sprintf('%10.3f', val(k)); rs = sprintf('%8.1f', round(val(k), 1)); end
    ok = ''; if ~isnan(paper(k)) && ~isnan(val(k)), if abs(round(val(k), 1) - paper(k)) < 1e-9, ok = '  [match]'; else, ok = '  [DIFFERS]'; end, end
    fprintf('%-8s %10.3f %8.3f %8.3f %8.3f %s %s %8.1f  %s%s\n', col{k}, base(k), cz(k), csw(k), cot(k), vs, rs, paper(k), note{k}, ok);
end
fprintf('\nPrior-switch inputs (n, mean d, sd d), d = log pi_Julia - log pi_Dynare:\n');
for c = fieldnames(SW)', fprintf('  %-4s n %d  mean %.3f  sd %.3f  correction %.3f\n', c{1}, SWd.(c{1}), SW.(c{1})); end
fprintf('AI-G cross-check (direct route): MHM %.3f + switch %.3f = %.3f (rounded %.1f; quoted in the table note)\n', J.ai, SW.ai, aigd, round(aigd, 1));
if isnan(aiw), fprintf('AI-G identity route: Updated %.3f + log E_Upd[S/W]; log E_Upd[S/W] is not stored (run bf_gfc_save.jl).\n', upd);
else, fprintf('AI-G identity route: Updated %.3f + log E_Upd[S/W] %.3f (bf_gfc_logESW.csv)\n', upd, aiw); end

T = table(col, base, cz, csw, cot, val, round(val, 1), paper, note, ...
    'VariableNames', {'column', 'base', 'logZ_correction', 'prior_switch', 'other', 'assembled', 'assembled_rounded', 'paper', 'how'});
writetable(T, fullfile(here, 'table2_mdd_assembled.csv'));
fprintf('wrote %s\n', fullfile(here, 'table2_mdd_assembled.csv'));
end

function v = local_at05(f, col)
X = readtable(f); i = find(abs(X.p - 0.5) < 1e-9, 1); assert(~isempty(i), 'no p = 0.5 row in %s', f); v = X.(col)(i);
end

function z = local_logZ(f)
t = fileread(f); m = regexp(t, '\[Z_irf\][^\n]*log Z (-?[0-9.]+)', 'tokens');
assert(~isempty(m), 'no "[Z_irf] ... log Z" line in %s', f); z = str2double(m{end}{1});
end

function v = lme(x)
m = max(x); v = m + log(mean(exp(x - m)));
end

function p = local_paper_row(f)
t = fileread(f); L = regexp(t, '[^\n]*Log marginal data density[^\n]*&[^\n]*', 'match');
assert(~isempty(L), 'Table 2 MDD row not found in %s', f);
m = regexp(L{1}, '\$(-?[0-9]+\.[0-9]+)\$', 'tokens'); p = cellfun(@(c) str2double(c{1}), m)';
assert(numel(p) == 11, 'expected 11 entries in the MDD row of %s, found %d', f, numel(p));
end
