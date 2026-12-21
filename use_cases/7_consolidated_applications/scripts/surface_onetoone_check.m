function surface_onetoone_check()
% 2026-12-21: check behind fig:surface (fig_surface_models.m). The figure draws each point (s, t) of the plane of
% surface_nsp.jl at its Phillips-curve slope kappa and sacrifice ratio SR12 (log axes). The drawing is a faithful map of
% the plane only if (s, t) -> (log kappa, log SR12) is one to one on the region shown, i.e. the surface does not fold.
% Sufficient here: the Jacobian determinant has one sign at every grid point within each band. Finite differences on the
% 41 x 41 grid (MATLAB gradient). Input: 6_extended_elb/surface_nsp.csv. Output: console, e.g. "Z >= -100: 1322 points,
% J>0 1322, J<0 0" (the figure shows Z >= -100, Z = Updated log posterior relative to its maximum).
S = fileparts(mfilename('fullpath'));
T = readtable(fullfile(S, '..', '..', '6_extended_elb', 'surface_nsp.csv'));
s = unique(T.s); t = unique(T.t); G = @(v) reshape(v, numel(t), numel(s));
post = G(T.ll) + G(T.lp); Z = post - max(post(:), [], 'omitnan');
X = log(G(T.kappa)); Y = log(G(T.sr12));
[Xs, Xt] = gradient(X, s, t); [Ys, Yt] = gradient(Y, s, t); J = Xs .* Yt - Xt .* Ys;
for c = [-40 -60 -80 -100]
    k = Z >= c & isfinite(J);
    fprintf('Z >= %d: %d points, J>0 %d, J<0 %d, min J %.3g\n', c, sum(k(:)), sum(J(k) > 0), sum(J(k) < 0), min(J(k)));
end
fprintf('==SURFACE ONE-TO-ONE CHECK DONE==\n');
end
