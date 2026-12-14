function chain_summary(d, mod, sub)
% Per-chain log-posterior mean (after a 20% burn-in), the highest draw, and medians of key parameters (2026-10-22).
% D = model folder, MOD = mod name; reads D/MOD/SUB (default 'metropolis', e.g. 'metropolis_r1' for a kept round). Copyright 2026 Z. Jakab & M. Farkas.
if nargin < 3, sub = 'metropolis'; end
f = dir(fullfile(d, mod, sub, [mod '_mh*_blck*.mat']));
r = load(fullfile(d, mod, 'Output', [mod '_results.mat']), 'bayestopt_'); nm = cellstr(r.bayestopt_.name);
pk = {'cprobp','cprobw','cfc','crpi','csigma','chabb','crhopinf','crhob','ctrend','crr'};
X = cell(4,1); L = cell(4,1);
for i = 1:numel(f)
    b = sscanf(regexp(f(i).name,'blck\d+','match','once'),'blck%d');
    z = load(fullfile(f(i).folder, f(i).name), 'x2', 'logpo2');
    X{b} = [X{b}; z.x2]; L{b} = [L{b}; z.logpo2];
end
fprintf('== %s/%s\n', mod, sub);
for b = 1:4
    n = numel(L{b}); k = round(0.2*n)+1:n; [mx, j] = max(L{b});
    fprintf('chain %d: lp mean %.2f max %.2f (at draw %d of %d) | medians:', b, mean(L{b}(k)), mx, j, n);
    for p = 1:numel(pk), q = find(strcmp(nm, pk{p})); if ~isempty(q), fprintf(' %s %.3f', pk{p}, median(X{b}(k,q))); end, end
    q = find(strcmp(nm,'cprobp')); c = find(strcmp(nm,'cfc')); tp = X{b}(k,q); kk = (1-0.99*tp).*(1-tp)./tp./((X{b}(k,c)-1)*10+1);
    fprintf(' kKim %.5f\n', median(kk));
end
end
