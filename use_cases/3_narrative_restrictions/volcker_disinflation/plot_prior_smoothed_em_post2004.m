% plot_prior_smoothed_em_post2004.m (2026-11-16)
% One-panel version of plot_prior_smoothed_em.m for §4.1 after the Volcker application was cut: the prior-implied
% smoothed monetary-policy shock on the extended sample (sw07_prior_smoothed_em_extended_results.mat, unchanged),
% shown from 2005Q1 only. No Volcker shading, no draw count in the title, no y-axis label (coauthor's caption note).
% Gray shading: the lower-bound windows 2009Q1-2015Q4 and 2020Q2-2022Q1, as in the original panel (b).
% Output: <paper repo>/Figures/prior_smoothed_em_motivation.pdf (overwrites the two-panel version).
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); out_pdf = fullfile(NSP_.FIG_DIR, 'prior_smoothed_em_motivation.pdf');
r = load(fullfile(here, 'sw07_prior_smoothed_em_extended_results.mat'));
k = r.dates >= 2005; d = r.dates(k); em = r.em_draws(:, k);
fprintf('[post2004] %d draws, %d quarters, %.2f to %.2f\n', size(em,1), numel(d), d(1), d(end));
p = prctile(em, [5 16 50 84 95], 1);
fig = figure('Color','w','Units','inches','Position',[1 1 10 4.2]); ax = gca; hold(ax,'on');
yl = [-2.5 2.5];
for w = [2009.00 2015.75; 2020.25 2022.00]'
    patch('XData',[w(1) w(2) w(2) w(1)],'YData',[yl(1) yl(1) yl(2) yl(2)], ...
          'FaceColor',[0.86 0.86 0.86],'EdgeColor','none','FaceAlpha',0.6,'HandleVisibility','off');
end
fill([d fliplr(d)], [p(1,:) fliplr(p(5,:))], [0.85 0.88 0.95], 'EdgeColor','none','FaceAlpha',0.6);
fill([d fliplr(d)], [p(2,:) fliplr(p(4,:))], [0.55 0.65 0.85], 'EdgeColor','none','FaceAlpha',0.7);
plot(d, p(3,:), '-', 'Color', [0.10 0.20 0.50], 'LineWidth', 1.5);
plot([d(1) d(end)], [0 0], '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.5);
xlim([2005 max(d)]); ylim(yl);
set(ax,'FontSize',10,'Box','on','TickDir','out'); grid(ax,'on'); ax.GridAlpha = 0.12;
exportgraphics(fig, out_pdf, 'ContentType', 'vector');
fprintf('Saved %s\n', out_pdf);
