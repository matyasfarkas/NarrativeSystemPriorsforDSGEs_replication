function build_sw07_dataset_2026_10_27()
% Rebuild of the seven SW07 observables, 1947Q3-2025Q4 (2026-10-27; user: "Rebuild it based on the original file and
% my manual updates ... Check multiple times").
% Inputs: (1) sw07_xls_raw_1947Q1_2023Q4.csv = the raw FRED columns of sheet data_update of
%   NSP_replication/data/sw07_baseline/usmodel_data.xls (the user's 2024-vintage manual update; the sheet's formula
%   columns dc..robs are dead, every cell reads =#N/A, so the observables are rebuilt from the raw columns);
%   (2) fred_data_2026_10_27/*.csv (FRED, downloaded 2026-10-27) for 2024Q1-2025Q4.
% Definitions (Smets-Wouters 2007 replication files): consumption = PCEC/GDPDEF/pop, investment = FPI/GDPDEF/pop,
%   output = GDPC96/pop, hours = 100*log(PRS85006023*CE16OV/pop), real wage = PRS85006103/GDPDEF, rate = FEDFUNDS/4;
%   dc, dinve, dy, pinfobs (GDPDEF), dw = 100*dlog; labobs = hours minus a constant such that its 1947Q3-2004Q4 mean
%   equals the SW07 file's; pop = CNP16OV (1948Q1 on; 1947 back-cast with LNS10000000 growth; SW07 used LNS10000000,
%   discontinued 2005, identical concept).
% Splice: xls levels through 2023Q4; from 2024Q1 the growth rates / hours changes / rate of the FRED 2026 vintage
%   (no level jump from the vintage change). dw after 2023Q4 uses COMPNFB (FRED id of nonfarm business compensation
%   per hour; PRS85006103 is no longer served by fredgraph) after checking that COMPNFB/PRS85006103 is a constant.
% Output: usmodel_data_rebuilt_2026_10_27.csv/.mat (314 rows, 1947Q3-2025Q4), figure usmodel_data_rebuilt_2026_10_27.png/pdf.
% Copyright 2026 Z. Jakab & M. Farkas.
here = fileparts(mfilename('fullpath')); FD = fullfile(here, 'fred_data_2026_10_27');
R = readtable(fullfile(here, 'sw07_xls_raw_1947Q1_2023Q4.csv'), 'TextType', 'char'); if isdatetime(R.date), R.date = cellstr(datestr(R.date, 'yyyy-mm-dd')); end; assert(height(R) == 308 && strcmp(R.date{1}, '1947-01-01') && strcmp(R.date{end}, '2023-10-01'));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..')); NSP_ = config(); O = load(fullfile(NSP_.DATA, 'sw07_baseline', 'usmodel_data.mat'));
nq = 316; yq = [1947 + floor((0:nq-1)'/4), mod((0:nq-1)', 4) + 1]; lab = arrayfun(@(i) sprintf('%dQ%d', yq(i,1), yq(i,2)), 1:nq, 'uni', 0)';
fq = @(s) fredq(fullfile(FD, [s '.csv']), yq);
FR = struct(); for s = {'GDPC1','GDPDEF','PCEC','FPI','CE16OV','FEDFUNDS','CNP16OV','PRS85006023','COMPNFB'}, FR.(s{1}) = fq(s{1}); end
pad = @(v) [v; NaN(8,1)];
GDP = pad(R.GDPC96); DEF = pad(R.GDPDEF); PCEC = pad(R.PCEC); FPI = pad(R.FPI); CE = pad(R.CE16OV); FF = pad(R.FEDFUNDS); LNS = pad(R.LNS10000000); CNP = pad(R.CNP16OV); H23 = pad(R.PRS85006023); W = pad(R.PRS85006103);
pop = CNP; i48 = find(yq(:,1) == 1948 & yq(:,2) == 1, 1); for i = i48-1:-1:1, pop(i) = pop(i+1) * LNS(i) / LNS(i+1); end
i23 = find(yq(:,1) == 2023 & yq(:,2) == 4, 1); i19 = find(yq(:,1) == 2019 & yq(:,2) == 1, 1);
% COMPNFB vs PRS85006103: same concept up to base year?
rat = W ./ FR.COMPNFB; m = ~isnan(rat); fprintf('[build] PRS85006103(xls)/COMPNFB(FRED) over %d quarters: mean %.5f, min %.5f, max %.5f (2019Q1-2023Q4: %.5f .. %.5f)\n', sum(m), mean(rat(m)), min(rat(m)), max(rat(m)), min(rat(i19:i23)), max(rat(i19:i23)));
fprintf('[build] vintage ratio xls/FRED at 2023Q4: GDP %.5f DEF %.5f PCEC %.5f FPI %.5f CE %.5f CNP %.5f H23 %.5f FF %.5f\n', GDP(i23)/FR.GDPC1(i23), DEF(i23)/FR.GDPDEF(i23), PCEC(i23)/FR.PCEC(i23), FPI(i23)/FR.FPI(i23), CE(i23)/FR.CE16OV(i23), CNP(i23)/FR.CNP16OV(i23), H23(i23)/FR.PRS85006023(i23), FF(i23)/FR.FEDFUNDS(i23));
mk = @(GDP, DEF, PCEC, FPI, CE, FF, pop, H23, W) struct('cons', PCEC./DEF./pop, 'inv', FPI./DEF./pop, 'out', GDP./pop, 'hrs', 100*log(H23.*CE./pop), 'def', DEF, 'rw', W./DEF, 'rate', FF/4);
Lx = mk(GDP, DEF, PCEC, FPI, CE, FF, pop, H23, W); Lf = mk(FR.GDPC1, FR.GDPDEF, FR.PCEC, FR.FPI, FR.CE16OV, FR.FEDFUNDS, FR.CNP16OV, FR.PRS85006023, FR.COMPNFB);
dl = @(v) [NaN; 100*diff(log(v))]; obs = @(L) struct('dc', dl(L.cons), 'dinve', dl(L.inv), 'dy', dl(L.out), 'labobs', L.hrs, 'pinfobs', dl(L.def), 'dw', dl(L.rw), 'robs', L.rate);
Ox = obs(Lx); Of = obs(Lf); nm = {'dc','dinve','dy','labobs','pinfobs','dw','robs'};
r0 = 3:232; c = mean(Ox.labobs(r0)) - mean(O.labobs); Ox.labobs = Ox.labobs - c; Of.labobs = Of.labobs - c;
fprintf('[build] labobs constant %.6f (mean 1947Q3-2004Q4 = SW07 %.6f)\n', c, mean(O.labobs));
Fn = struct(); src = repmat({'xls'}, nq, 1); src(i23+1:end) = {'fred'};
for k = 1:7, v = Ox.(nm{k}); w = Of.(nm{k});
  if strcmp(nm{k}, 'labobs'), v(i23+1:end) = v(i23) + cumsum(diff(w(i23:end))); else, v(i23+1:end) = w(i23+1:end); end
  Fn.(nm{k}) = v; end
% checks
fprintf('[check] new vs original SW07 file 1947Q3-2004Q4 (mean diff, sd diff, corr): '); for k = 1:7, a = Fn.(nm{k})(r0); b = O.(nm{k}); fprintf('%s %+.3f/%.3f/%.3f  ', nm{k}, mean(a-b), std(a-b), corr(a,b)); end; fprintf('\n');
fprintf('[check] FRED-2026-based vs xls-based observables 2019Q1-2023Q4, mean |diff|: '); for k = 1:7, a = Ox.(nm{k})(i19:i23); b = Of.(nm{k})(i19:i23); if strcmp(nm{k},'labobs'), a = diff(a); b = diff(b); end; fprintf('%s %.3f  ', nm{k}, mean(abs(a-b), 'omitnan')); end; fprintf('\n');
assert(all(~isnan(Fn.robs(3:end))) && all(~isnan(Fn.pinfobs(3:end))) && all(~isnan(Fn.dy(3:end))) && all(~isnan(Fn.labobs(3:end))));
for k = 1:7, fprintf('[check] %-8s NaN rows after 1947Q3: %d; 2024Q1-2025Q4 nonNaN %d\n', nm{k}, sum(isnan(Fn.(nm{k})(3:end))), sum(~isnan(Fn.(nm{k})(i23+1:end)))); end
T = table(lab(3:end), src(3:end), Fn.dc(3:end), Fn.dinve(3:end), Fn.dy(3:end), Fn.labobs(3:end), Fn.pinfobs(3:end), Fn.dw(3:end), Fn.robs(3:end), 'VariableNames', [{'quarter','source'} nm]);
writetable(T, fullfile(here, 'usmodel_data_rebuilt_2026_10_27.csv'));
dc = Fn.dc(3:end); dinve = Fn.dinve(3:end); dy = Fn.dy(3:end); labobs = Fn.labobs(3:end); pinfobs = Fn.pinfobs(3:end); dw = Fn.dw(3:end); robs = Fn.robs(3:end); quarter = lab(3:end); source = src(3:end);
save(fullfile(here, 'usmodel_data_rebuilt_2026_10_27.mat'), 'dc', 'dinve', 'dy', 'labobs', 'pinfobs', 'dw', 'robs', 'quarter', 'source');
% figure: rebuilt vs current extended vs original SW07
C = load(fullfile(here, 'usmodel_data_extended_covidmissing.mat')); t = (1947.5:0.25:2025.75)';
fig = figure('Visible', 'off', 'Position', [0 0 1400 1500]); ttl = {'dc (consumption growth, %)','dinve (investment growth, %)','dy (output growth, %)','labobs (hours per capita, 100 log)','pinfobs (GDP deflator inflation, %)','dw (real wage growth, %)','robs (federal funds rate, %/4)'};
for k = 1:7, subplot(4, 2, k); hold on; plot(t, C.(nm{k}), 'r--', 'LineWidth', 0.8); plot(t, Fn.(nm{k})(3:end), 'b-', 'LineWidth', 1); plot(t(1:230), O.(nm{k}), 'k.', 'MarkerSize', 4); xline(1966, ':'); xline(2024, ':'); xlim([1947 2026]); title(ttl{k}); grid on; if k == 1, legend({'current extended','rebuilt 2026-10-27','SW07 original'}, 'Location', 'best'); end; end
subplot(4, 2, 8); axis off; text(0, 0.9, {'Rebuilt: SW07 definitions on the raw columns of usmodel_data.xls (2024 vintage, to 2023Q4),', 'FRED 2026-10-27 vintage growth rates from 2024Q1 (right of the dotted line).', 'Current extended: GPDIC1 investment, not per capita, COMPRNFB wages (hours fixed 2026-10-22).'}, 'FontSize', 10, 'VerticalAlignment', 'top');
print(fig, fullfile(here, 'usmodel_data_rebuilt_2026_10_27.png'), '-dpng', '-r110'); print(fig, fullfile(here, 'usmodel_data_rebuilt_2026_10_27.pdf'), '-dpdf', '-bestfit');
fprintf('[build] wrote usmodel_data_rebuilt_2026_10_27.{csv,mat,png,pdf} in %s\n', here);
end
function q = fredq(f, yq)
T = readtable(f, 'TextType', 'char'); d = datetime(T{:,1}, 'InputFormat', 'yyyy-MM-dd'); v = T{:,2}; if iscell(v), v = str2double(v); end
q = NaN(size(yq,1), 1);
for i = 1:size(yq,1), m = year(d) == yq(i,1) & quarter(d) == yq(i,2); if any(m), q(i) = mean(v(m), 'omitnan'); end; end
end
