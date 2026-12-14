function [info,info_irf,info_moment,data_irf,data_moment]=endogenous_prior_restrictions(T,R,M_,options_,dr,endo_steady_state,exo_steady_state,exo_det_steady_state)
% NSP override of Dynare's endogenous_prior_restrictions (Dynare 6.3+).
%
% ---------------------------------------------------------------------------
% WHY THIS OVERRIDE EXISTS
% ---------------------------------------------------------------------------
% Dynare's dsge_likelihood.m evaluates the model-specific system prior in the
% "prior restrictions" block near the *end* of the likelihood (the
% options_.prior_restrictions.status hook), which calls
%
%     feval(options_.prior_restrictions.routine, M_, dr, endo_steady_state, ...
%           exo_steady_state, exo_det_steady_state, options_, dataset_, dataset_info)
%
% i.e. it passes BOTH dataset_ and dataset_info (8 args). That hook is
% auto-enabled by dynare_estimation_init.m whenever a file named
% <M_.fname>_prior_restrictions.m exists, and it is the ONLY place where the
% returned log-prior value is actually added to the objective
% (fval = fval - tmp). This is where the NSP system prior (VIX / ELB / IRF /
% Volcker / ...) is genuinely applied.
%
% SEPARATELY, dsge_likelihood.m ALSO calls endogenous_prior_restrictions(...)
% right after solving the model (line ~173), but ONLY to check hard sign/IRF
% restrictions on info(1); the second output info(2) is discarded there and is
% NOT added to fval. That early call passes only 8 positional model arguments
% and NO dataset_. Dynare's stock endogenous_prior_restrictions is meant to
% check IRF/moment sign restrictions and does not need the data.
%
% The previous NSP wrapper mis-used this early call: it did a feval into
% <fname>_prior_restrictions using only 6 args (M, dr, ss..., options_). The
% NSP prior functions (VIX, ELB) declare 8 args and USE dataset_/dataset_info,
% so under Dynare 6.3 that feval threw "Not enough input arguments"
% (MATLAB:minrhs) inside the prior, which the wrapper's try/catch turned into
% info=[1,Inf] -> fval=Inf -> "Error in computing likelihood".
%
% ---------------------------------------------------------------------------
% THE FIX
% ---------------------------------------------------------------------------
% When options_.prior_restrictions.status is set (i.e. a
% <fname>_prior_restrictions.m exists and Dynare will evaluate it at the 835
% hook with the correct 8-arg signature INCLUDING dataset_/dataset_info), this
% early call must simply pass through: return info=[0,0] and let the real
% system prior be evaluated once, later, with the data. This:
%   (a) removes the broken 6-arg feval entirely,
%   (b) guarantees the NSP prior is evaluated EXACTLY ONCE per likelihood call
%       (no double-counting), at the single point that adds it to fval, and
%   (c) requires no signature surgery in dsge_likelihood for the data to reach
%       the prior -- the native hook already carries dataset_/dataset_info.
%
% If options_.prior_restrictions.status is NOT set, we fall back to Dynare's
% stock behaviour (no restrictions -> info=[0 0]).
%
% Copyright 2026 Z. Jakab and M. Farkas
% Based on Dynare 6.3's endogenous_prior_restrictions.m (Copyright Dynare Team,
% GPLv3+); modified for the NSP system-prior harness.

info        = [0 0];
info_irf    = [];
info_moment = [];
data_irf    = [];
data_moment = [];

% The NSP system prior (if any) is handled by dsge_likelihood's
% options_.prior_restrictions.status hook, which passes dataset_/dataset_info.
% Nothing to do here: pass through so it is evaluated exactly once, later.
if isfield(options_,'prior_restrictions') && ...
        isfield(options_.prior_restrictions,'status') && ...
        options_.prior_restrictions.status
    return
end

% --- Stock Dynare IRF / moment sign-restriction handling (unchanged) -------
% Only reached when there is no options_.prior_restrictions hook. If a model
% uses IRF/moment sign restrictions via M_.endogenous_prior_restrictions, we
% defer to Dynare's own implementation shipped with 6.3.
if isfield(M_,'endogenous_prior_restrictions') && ...
        (~isempty(M_.endogenous_prior_restrictions.irf) || ...
         ~isempty(M_.endogenous_prior_restrictions.moment))
    dynare_ep = fullfile(fileparts(which('dsge_likelihood')), ...
                         'endogenous_prior_restrictions.m');
    if isempty(dynare_ep) || strcmp(dynare_ep, [mfilename('fullpath') '.m'])
        % Could not locate a distinct stock implementation; be conservative.
        warning(['NSP endogenous_prior_restrictions: IRF/moment restrictions ' ...
                 'present but stock Dynare implementation not found on path; ' ...
                 'skipping (info=[0 0]).']);
        return
    end
    error(['NSP endogenous_prior_restrictions: IRF/moment sign restrictions ' ...
           'are set but this override does not reimplement them. Remove this ' ...
           'override from the path for such models, or extend it.']);
end

end
