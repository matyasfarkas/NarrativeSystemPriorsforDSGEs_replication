% Extract the Farkas-Jakab-Linde (2026) US r* estimate as an external path prior
% for the SW07 NSP. We use their headline object -- the 5-year-ahead real natural
% rate from the m1010 DSGE (ss20, para=full, latest vintage), the series behind
% the published charts (02_rstar_and_output_gap / 08_uncertainty_bands): a trough
% near -0.8% in 2012-2016 and a post-Covid RISE to +1.85% by 2024. We demean it
% by its own full-sample mean (so it becomes a deviation from long-run r*, to
% match the SW07 rstar state, a deviation from steady state) and attach the
% period-by-period tightness = their 68% posterior band half-width (posterior
% bands as system-prior tightness). Units are annualized percent; the SW07 rstar
% state is quarterly, so target and sd are divided by 4.

repo = getenv('RSTAR_REPO');   % local clone of the external repository rstarBrookings2017 (vintage 250825); only needed to rebuild the shipped rstar_external.mat
F = fullfile(repo, 'dsge/output_data/m1010/ss20/forecast/tables', ...
             'hist_Forward5YearRealNaturalRate_cond=none_para=full_vint=250825.csv');
T = readtable(F, 'VariableNamingRule', 'preserve');

d   = datetime(T.date);
lvl = T.('mean');                                    % r* level, annual %
lb68 = T.('68.0% LB'); ub68 = T.('68.0% UB');        % 68% posterior band
ok = ~isnat(d) & ~isnan(lvl);
d = d(ok); lvl = lvl(ok); lb68 = lb68(ok); ub68 = ub68(ok);

yr = year(d); qtr = floor((month(d)-1)/3) + 1;
dt = yr + (qtr-1)/4;

grand = mean(lvl);                                   % full-sample mean level
dev_annual = lvl - grand;                            % deviation from long-run, annual %
sd_annual  = max((ub68 - lb68)/2, 0.10);             % 68% half-width = posterior 1-sigma
                                                     % (floored at 0.10% to avoid over-tight anchoring)

target_q = dev_annual / 4;                           % SW07 rstar state units (quarterly)
sd_q     = sd_annual  / 4;

% HLW natural rate (the FOIL, never used in estimation) for the section/plot.
hlw = [];
try
    H = readtable(fullfile(repo,'plot/Tables/LaubachWilliamsrstar.csv'), 'VariableNamingRule','preserve');
    hlw = H;   % keep raw; the plot script aligns it
catch
end

fprintf('external r*: %d quarters %.2f-%.2f ; grand mean level = %.3f%%\n', numel(dt), dt(1), dt(end), grand);
seg = @(v,a,b) mean(v(dt>=a & dt<b));
fprintf('dev(annual): 60-85 %+.2f  85-08 %+.2f  08-12 %+.2f  12-16 %+.2f  16-20 %+.2f  20-25 %+.2f\n', ...
        seg(dev_annual,1960,1985), seg(dev_annual,1985,2008), seg(dev_annual,2008,2012), ...
        seg(dev_annual,2012,2016), seg(dev_annual,2016,2020), seg(dev_annual,2020,2026));
fprintf('sd(annual, 68%%): 08-12 %.2f  12-16 %.2f  20-25 %.2f  (min %.2f max %.2f)\n', ...
        seg(sd_annual,2008,2012), seg(sd_annual,2012,2016), seg(sd_annual,2020,2026), min(sd_annual), max(sd_annual));
fprintf('post-Covid RISE 12-16 trough -> 24: %+.2f pp (level)\n', seg(lvl,2023,2025)-seg(lvl,2012,2016));

save(fullfile(pwd,'rstar_external.mat'), 'dt','lvl','dev_annual','sd_annual','target_q','sd_q','grand');
fprintf('saved rstar_external.mat\n');
