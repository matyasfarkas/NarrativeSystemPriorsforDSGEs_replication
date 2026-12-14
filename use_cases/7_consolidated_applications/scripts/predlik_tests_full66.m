function predlik_tests_full66(pvfile)
% 2026-11-16: copy of predlik_tests_sw236.m on the full-sample posterior scores (estimator mc, predlik_sw236full66_long.csv).
% Original header: tests on the 2005-2024 WCC predictive scores (estimator mc, rebuilt SW07 data, predlik_sw236*_long.csv).
% For each pair (A,B), subset and horizon: d_t = ln p_A(y_t|.) - ln p_B(y_t|.) over the scored targets.
%   sum and mean of d; Amisano-Giacomini (2007) t-statistic with a Newey-West (Bartlett) long-run variance,
%   bandwidth L = max(h-1, floor(4 (n/100)^(2/9))); p-value from N(0,1) and, with the Harvey-Leybourne-Newbold
%   (1997) small-sample factor, from t(n-1).
%   The same over targets outside the lower-bound period (2009Q1-2015Q4) and the sum of d by episode.
% Optional PVFILE: a per-observable long file (predlik_sw236pv_long.csv); then the pairs are run on its subsets.
here = fileparts(mfilename('fullpath'));
P = fullfile(here, '..', 'fit_eval', 's66final');
if nargin < 1 || isempty(pvfile)
    files = {'predlik_sw236full66_long.csv'};
    tag = 'sw236full66';
else
    files = {pvfile}; tag = erase(erase(pvfile, 'predlik_'), '_long.csv');
end
T = table();
for f = 1:numel(files)
    t = readtable(fullfile(P, files{f}), 'Delimiter', ',', 'TextType', 'char');
    t = t(~isnan(t.logpl), :);                                 % 2020Q1-Q3 targets are missing in the data
    T = [T; t(strcmp(t.estimator, 'mc'), {'column','target','h','subset','logpl'})]; %#ok<AGROW>
end
cols = unique(T.column);
pairs = {'elb','upd'; 'ei','upd'; 'sd','upd'; 'irf','ei'; 'irf','upd'; 'ei04sw','upd'; 'irf','ei04sw'; 'irf','publ'; 'upd','publ'; 'hf','upd'; 'vix','upd'; 'rstar','upd'; 'volckerbk','publ'; 'plcA','upd'; 'plcB','upd'; 'irf','plcA'; 'irf','plcB'};   % placebos added 2026-11-09
pairs = pairs(all(ismember(pairs, cols), 2), :);
subs = unique(T.subset, 'stable');
H = [1 4 8];
yq = @(s) cellfun(@(x) str2double(x(1:4)) + (str2double(x(6)) - 1) / 4, s);
ep = {'2005Q1-2007Q4', 2005, 2007.75; '2008Q1-2009Q2', 2008, 2009.25; '2009Q3-2015Q4', 2009.5, 2015.75; ...
      '2016Q1-2019Q4', 2016, 2019.75; '2020Q4-2024Q4', 2020.75, 2024.75};
elb = [2009, 2015.75];
fo = fopen(fullfile(P, sprintf('predlik_tests_%s.csv', tag)), 'w');
fprintf(fo, 'A,B,subset,h,window,n,sum_d,mean_d,se_nw,t_nw,p_normal,p_hln_t\n');
fe = fopen(fullfile(P, sprintf('predlik_episodes_%s.csv', tag)), 'w');
fprintf(fe, 'A,B,subset,h,episode,n,sum_d\n');
for i = 1:size(pairs,1)
    for k = 1:numel(subs)
        for h = H
            a = T(strcmp(T.column, pairs{i,1}) & strcmp(T.subset, subs{k}) & T.h == h, :);
            b = T(strcmp(T.column, pairs{i,2}) & strcmp(T.subset, subs{k}) & T.h == h, :);
            [tg, ia, ib] = intersect(a.target, b.target, 'stable');
            assert(numel(tg) == height(a) && numel(tg) == height(b), 'target mismatch %s/%s', pairs{i,:});
            d = a.logpl(ia) - b.logpl(ib); q = yq(tg);
            [~, o] = sort(q); d = d(o); q = q(o);
            out = ~(q >= elb(1) & q <= elb(2));
            wins = {'all', true(size(d)); 'ex_ELB_2009_2015', out; 'post_target_2020Q4_2024Q4', q >= 2020.75};   % last: after the IRF target's VAR sample (2020m2); n=17, only h=1 is a test (HAC bandwidth eats the sample at h=4,8)
            for w = 1:3
                x = d(wins{w,2}); n = numel(x);
                L = max(h - 1, floor(4 * (n / 100)^(2/9)));
                se = sqrt(nw_lrv(x, L) / n);
                tn = mean(x) / se;
                hln = sqrt((n + 1 - 2*h + h*(h-1)/n) / n);       % HLN correction factor
                fprintf(fo, '%s,%s,%s,%d,%s,%d,%.3f,%.4f,%.4f,%.3f,%.4f,%.4f\n', pairs{i,1}, pairs{i,2}, subs{k}, h, ...
                        wins{w,1}, n, sum(x), mean(x), se, tn, 2*(1 - normcdf(abs(tn))), 2*(1 - tcdf(abs(tn*hln), n-1)));
            end
            for e = 1:size(ep,1)
                m = q >= ep{e,2} & q <= ep{e,3};
                fprintf(fe, '%s,%s,%s,%d,%s,%d,%.3f\n', pairs{i,1}, pairs{i,2}, subs{k}, h, ep{e,1}, sum(m), sum(d(m)));
            end
        end
    end
end
fclose(fo); fclose(fe);
fprintf('==TESTS DONE== %s\n', tag);
end

function v = nw_lrv(x, L)
% Newey-West (Bartlett) long-run variance of x
x = x(:) - mean(x); n = numel(x);
v = x' * x / n;
for j = 1:L
    v = v + 2 * (1 - j / (L + 1)) * (x(1+j:n)' * x(1:n-j)) / n;
end
end
