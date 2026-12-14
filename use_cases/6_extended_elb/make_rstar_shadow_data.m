% make_rstar_shadow_data.m
% ---------------------------------------------------------------------------
% Bake the Julia r* data setup into a Dynare-loadable .mat, for the ported
% "tvprstar" specification (sw07_tvprstar.mod). Reproduces two runtime steps
% that the Julia scripts do in-memory (run_rstar_hmc.jl / run_rstar_baseline.jl):
%
%   (1) SHADOW SWAP: at the ELB quarters, replace the raw FEDFUNDS-based robs
%       with the Wu-Xia shadow rate qsh/4 (quarterly units) from
%       shadow_quarterly.mat. Dynare cannot swap at runtime, so we do it here.
%
%   (2) TIME-VARYING SOFT ME via the two-observable trick: Dynare's measurement
%       error (stderr on a varobs) is CONSTANT over time, but the Julia smoother
%       adds me_sd^2 to the robs innovation variance ONLY at the ELB quarters.
%       To replicate this we split the interest-rate observable into:
%         robs        : the (shadow-swapped) rate, observed EVERYWHERE EXCEPT the
%                       ELB quarters -> NaN at ELB quarters. No ME (trusted).
%         robs_shadow : the (shadow-swapped) rate, observed ONLY at the ELB
%                       quarters -> NaN elsewhere. Carries a fixed ME of me_sd
%                       (=0.30, the headline "me0p30" run) via a model shock.
%       Because in each period exactly one of {robs, robs_shadow} is observed,
%       the effective 7-observable innovation is identical to Julia's; the only
%       difference vs a plain robs is the added me_sd^2 on the ELB-quarter rows.
%
% OUTPUT: usmodel_data_rstar_shadow_covidmissing.mat
%   Columns for varobs in sw07_tvprstar.mod:
%     dy dc dinve labobs pinfobs dwobs robs robs_shadow
%   (dwobs is the model name; the source column in the raw file is 'dw'.)
%
% ===========================================================================
% FLAG 1 (ELB / COVID overlap -- verified behaviour):
%   The covidmissing dataset sets 2020Q1-Q3 to NaN (raw indices 291-293). The
%   ELB window 2020Q2-2022Q1 (raw 292-299) overlaps 2020Q2-Q3 (raw 292,293).
%   The shadow swap reads the raw date and writes qsh/4, which is FINITE at
%   292,293 -> so robs_shadow ends up OBSERVED at 2020Q2 and 2020Q3 (the
%   interest rate is present via the shadow rate). But the SIX OTHER observables
%   (dy,dc,dinve,labobs,pinfobs,dwobs) remain COVID-missing (NaN) at 291-293.
%   Net effect vs the Julia HEADLINE run (no-COVID dataset, all 7 present at all
%   36 ELB quarters): at 2020Q2 and 2020Q3 only the rate is observed here, the
%   other six are dropped by the missing-data filter. All 36 ELB quarters DO get
%   the shadow rate. This is a GENUINE, per-observable divergence at 2 quarters,
%   driven by the covidmissing requirement -- flagged, not silently resolved.
%   (2020Q1 = raw 291 is COVID-missing and NOT an ELB quarter, so robs is NaN
%    there and nothing is spliced -- correct.)
% ===========================================================================
warning off

script_dir = fileparts(mfilename('fullpath'));
cd(script_dir);

ME_SD = 0.30;   % headline me0p30_quarterly. (run_rstar_hmc.jl default is 1.0,
                % which is NOT the headline -- see spec. Set to match the run
                % you are validating against.)

% =====================================================================
% Two variants are produced:
%   VARIANT=1 (production) : usmodel_data_extended_covidmissing.mat
%       COVID 2020Q1-Q3 missing. -> usmodel_data_rstar_shadow_covidmissing.mat
%       -> only ~34/36 ELB quarters get the shadow swap (FLAG 1).
%   VARIANT=2 (validation) : usmodel_data_extended_with_emobs.mat
%       No COVID NaNs, all 36 ELB quarters swapped -> reproduces the Julia
%       reference config (loglik=-2041.61 pre-flight).
%       -> usmodel_data_rstar_shadow_validation.mat
% Set VARIANT below (or wrap in a for-loop).
% =====================================================================
VARIANT = 1;
if VARIANT == 1
    infile  = 'usmodel_data_extended_covidmissing.mat';
    outfile = 'usmodel_data_rstar_shadow_covidmissing.mat';
    metafile= 'rstar_dynare_meta.mat';
else
    infile  = 'usmodel_data_extended_with_emobs.mat';
    outfile = 'usmodel_data_rstar_shadow_validation.mat';
    metafile= 'rstar_dynare_meta_validation.mat';
end

% --- 1. base data (1947Q3 start, 314 quarters) ---
D = load(infile);
T = numel(D.robs);
first_year = 1947; first_q = 3;                 % raw file anchor
yr = zeros(T,1); qt = zeros(T,1); y=first_year; q=first_q;
for t=1:T, yr(t)=y; qt(t)=q; q=q+1; if q==5, q=1; y=y+1; end, end
dt = yr + (qt-1)/4;                              % decimal date per row

% --- 2. ELB indices in the RAW (1947Q3) frame ---------------------------
% Julia elb_indices are anchored at 1954Q3 (index 1 = 1954Q3). 1954Q3 is raw
% index 29, so raw_elb = julia_elb + 28.
% Julia: vcat(219:246, 264:271)  ==>  2009Q1-2015Q4 and 2020Q2-2022Q1.
julia_elb = [219:246, 264:271];
raw_elb   = julia_elb + 28;                      % 247:274, 292:299
elb_flag  = false(T,1); elb_flag(raw_elb) = true;
fprintf('ELB quarters (raw frame): %d, dates %.2f .. %.2f (with gaps)\n', ...
        numel(raw_elb), dt(raw_elb(1)), dt(raw_elb(end)));

% --- 3. shadow rate, spliced into robs at ELB quarters -------------------
S = load('shadow_quarterly.mat'); qd = S.qd(:); qsh = S.qsh(:);
robs = D.robs(:);          % raw FFR-based robs (quarterly), NaN at 1..28 & 291-293
nsw = 0;
for t = raw_elb
    j = find(abs(qd - dt(t)) < 0.01, 1);
    if ~isempty(j) && isfinite(qsh(j))
        robs(t) = qsh(j)/4;    % quarterly units, matches Julia
        nsw = nsw + 1;
    end
end
fprintf('shadow swap: %d ELB quarters filled with qsh/4\n', nsw);

% --- 4. two-observable split --------------------------------------------
robs_full   = robs;              % copy of shadow-swapped rate
robs        = robs_full;
robs_shadow = robs_full;
robs(elb_flag)        = NaN;     % robs observed everywhere EXCEPT ELB quarters
robs_shadow(~elb_flag) = NaN;    % robs_shadow observed ONLY at ELB quarters
% (COVID-missing quarters that are also ELB stay NaN in robs_shadow because
%  robs_full is NaN there -- FLAG 1.)

% --- 5. rename dw -> dwobs and assemble ---------------------------------
dy=D.dy(:); dc=D.dc(:); dinve=D.dinve(:); labobs=D.labobs(:);
pinfobs=D.pinfobs(:); dwobs=D.dw(:);

save(outfile, ...
     'dy','dc','dinve','labobs','pinfobs','dwobs','robs','robs_shadow');

fprintf('saved %s  (ME_SD=%.2f)\n', outfile, ME_SD);
fprintf('shadow-swapped quarters: %d  (expect 36 for validation variant, ~34 for covidmissing)\n', nsw);
fprintf('robs   observed: %d rows (NaN %d)\n', sum(~isnan(robs)),  sum(isnan(robs)));
fprintf('robs_shadow obs: %d rows (NaN %d)\n', sum(~isnan(robs_shadow)), sum(isnan(robs_shadow)));

% Also emit the ELB flag / dates for the prior_restrictions anchor alignment.
dates_raw = [yr qt];
save(metafile, 'elb_flag','dates_raw','dt','raw_elb','ME_SD');
fprintf('saved %s\n', metafile);
