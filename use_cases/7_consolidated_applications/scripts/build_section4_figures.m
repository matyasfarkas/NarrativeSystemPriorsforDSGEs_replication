% build_section4_figures.m (2026-11-10)
% Figures for the rewritten Section 4, from verified draw files only:
%   (1) fig_volcker_prior_s66.pdf      prior-predictive Volcker shares (Section 4.1)
%   (2) fig_volcker_post_s66.pdf       prior vs Volcker posterior, same two statistics
%       input: 3_narrative_restrictions/volcker_disinflation/julia_hmc/NSPVolckerHMC/output_s66_volcker_shares_draws.csv
%              (original SW07 data 1966Q1-2004Q4; 7,939 kept prior draws; 1,000 posterior draws)
%   (3) fig_elb_em_s66.pdf             smoothed MP shock 2007Q1-2019Q4, Updated / ELB / E+I posteriors (500 draws each)
%       input: 6_extended_elb/elb_em_paths_s66.csv (elb_em_paths_s66.jl; data index 1 = 1966Q1)
%   (4) fig_sd_share_s66.pdf           posterior supply share of the 2021-23 surge: Updated, plug-in, exact
%       input: 6_extended_elb/shares_updated_draws.csv; ELBNSPHMC/output_sd_{plugin,pm}/draws_seed*.csv (last column = share)
% Output folder: the paper repository's Figures/.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));          % .../NSP/use_cases
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); out  = NSP_.FIG_DIR;
grey = [0.55 0.55 0.55]; blue = [0.00 0.30 0.65]; orange = [0.85 0.40 0.00]; red = [0.75 0.10 0.10];

%% Volcker
V = readtable(fullfile(root, '3_narrative_restrictions', 'volcker_disinflation', 'julia_hmc', 'NSPVolckerHMC', ...
    'output_s66_volcker_shares_draws.csv'));
pr = strcmp(V.source, 'prior'); po = strcmp(V.source, 'posterior');
PB = readtable(fullfile(root, '3_narrative_restrictions', 'volcker_disinflation', 'julia_hmc', 'NSPVolckerHMC', ...
    'output_s66_volcker_shares_published_draws.csv'));   % Published posterior, no narrative prior (1,000 draws)
fprintf('Volcker: %d prior, %d posterior draws\n', sum(pr), sum(po));
fprintf('  1979Q4 share: prior median %.3f P(>.5) %.4f | posterior mean %.3f [%.3f %.3f]\n', median(V.dominance_1979Q4(pr)), ...
    mean(V.dominance_1979Q4(pr) > .5), mean(V.dominance_1979Q4(po)), quantile(V.dominance_1979Q4(po), [.05 .95]));
fprintf('  cumulative share: prior median %.3f P(>.5) %.4f | posterior mean %.3f [%.3f %.3f]\n', median(V.abs_share_79_82(pr)), ...
    mean(V.abs_share_79_82(pr) > .5), mean(V.abs_share_79_82(po)), quantile(V.abs_share_79_82(po), [.05 .95]));
for withpost = [false true]
    f = figure('Units', 'centimeters', 'Position', [2 2 18 7], 'Color', 'w');
    stats = {'dominance_1979Q4', 'abs_share_79_82'};
    ttl = {'(a) 1979Q4 share (targeted)', '(b) 1979Q3-1982Q4 share (not targeted)'};
    xl = {[-0.5 1], [0 0.6]};
    for k = 1:2
        subplot(1, 2, k); hold on; box off;
        x = V.(stats{k}); g = linspace(xl{k}(1), xl{k}(2), 400);
        dp = ksdensity(x(pr), g); hp = fill([g fliplr(g)], [dp zeros(size(dp))], grey, 'FaceAlpha', 0.35, 'EdgeColor', grey);
        hs = hp; lab = {'SW07 prior'};
        if withpost
            xb = PB.(stats{k}); hb = plot(g, ksdensity(xb, g), 'Color', orange, 'LineWidth', 1.4, 'LineStyle', '-.'); hs(end+1) = hb; lab{end+1} = 'Posterior, no narrative prior';
            dq = ksdensity(x(po), g); hq = plot(g, dq, 'Color', blue, 'LineWidth', 1.6); hs(end+1) = hq; lab{end+1} = 'Posterior, narrative prior';
        end
        if k == 1
            ht = plot(g, normpdf(g, 0.65, 0.20), '--', 'Color', red, 'LineWidth', 1.2); hs(end+1) = ht; lab{end+1} = 'Narrative target';
            legend(hs, lab, 'Location', 'northwest', 'FontSize', 7, 'Box', 'off', 'AutoUpdate', 'off');
        end
        xline(0.5, ':', 'Color', [0 0 0]); xlim(xl{k}); title(ttl{k}, 'FontWeight', 'normal', 'FontSize', 9);
        set(gca, 'FontSize', 8, 'YTick', []);
    end
    if withpost, name = 'fig_volcker_post_s66.pdf'; else, name = 'fig_volcker_prior_s66.pdf'; end
    exportgraphics(f, fullfile(out, name), 'ContentType', 'vector'); close(f);
end

%% ELB smoothed monetary-policy shock
E = readtable(fullfile(root, '6_extended_elb', 'elb_em_paths_s66.csv'));
f = figure('Units', 'centimeters', 'Position', [2 2 16 7], 'Color', 'w'); hold on; box off;
yr = @(t) 1966 + (t - 1) / 4;
patch([yr(173) yr(200) yr(200) yr(173)], [-3 -3 3 3], [0.9 0.9 0.9], 'EdgeColor', 'none');
specs = {'Updated', grey; 'ELB', orange; 'E+I', blue}; h = gobjects(3, 1);
for k = 1:3
    r = strcmp(E.spec, specs{k, 1}); t = yr(E.t(r));
    if k < 3
        fill([t; flipud(t)], [E.p05(r); flipud(E.p95(r))], specs{k, 2}, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    end
    h(k) = plot(t, E.p50(r), 'Color', specs{k, 2}, 'LineWidth', 1.5);
    if k == 3, set(h(k), 'LineStyle', '--'); end
end
yline(0, 'k'); xlim([2007 2020]); ylim([-3 3]); set(gca, 'FontSize', 8);
ylabel('standard deviations', 'FontSize', 8);
legend(h, {'Updated (no narrative prior)', 'ELB sign prior', 'ELB and inflation-response prior'}, 'Location', 'northeast', 'FontSize', 7, 'Box', 'off');
exportgraphics(f, fullfile(out, 'fig_elb_em_s66.pdf'), 'ContentType', 'vector'); close(f);

%% Supply share of the 2021-23 surge
U = readmatrix(fullfile(root, '6_extended_elb', 'shares_updated_draws.csv'));
pk = fullfile(root, '6_extended_elb', 'julia_hmc', 'ELBNSPHMC');
rd = @(d) cell2mat(cellfun(@(s) readmatrix(fullfile(pk, d, s), 'NumHeaderLines', 1), ...
    {'draws_seed1.csv', 'draws_seed2.csv', 'draws_seed3.csv', 'draws_seed4.csv'}, 'UniformOutput', false)');
Pl = rd('output_sd_plugin'); Px = rd('output_sd_pt'); pl = Pl(:, end); px = Px(:, end);
fprintf('S/D share: Updated mean %.3f [%.3f %.3f] n=%d | plug-in %.3f [%.3f %.3f] n=%d | exact %.3f [%.3f %.3f] n=%d\n', ...
    mean(U), quantile(U, [.05 .95]), numel(U), mean(pl), quantile(pl, [.05 .95]), numel(pl), mean(px), quantile(px, [.05 .95]), numel(px));
f = figure('Units', 'centimeters', 'Position', [2 2 12 7], 'Color', 'w'); hold on; box off;
g = linspace(0.2, 1, 500);
du = ksdensity(U, g); fill([g fliplr(g)], [du zeros(size(du))], grey, 'FaceAlpha', 0.35, 'EdgeColor', grey);
plot(g, ksdensity(pl, g), 'Color', orange, 'LineWidth', 1.4);
plot(g, ksdensity(px, g), 'Color', blue, 'LineWidth', 1.6);
ylim([0 1.45*max(ksdensity(pl, g))]); xline(0.5, ':', 'Color', [0 0 0]); set(gca, 'FontSize', 8, 'YTick', []); xlabel('supply share', 'FontSize', 8);
legend({'Updated (no narrative prior)', 'Narrative prior, kernel at smoothed shocks', 'Narrative prior, exact sampler'}, ...
    'Location', 'northeast', 'FontSize', 7, 'Box', 'off');
exportgraphics(f, fullfile(out, 'fig_sd_share_s66.pdf'), 'ContentType', 'vector'); close(f);
disp('==SECTION4 FIGURES DONE==')
