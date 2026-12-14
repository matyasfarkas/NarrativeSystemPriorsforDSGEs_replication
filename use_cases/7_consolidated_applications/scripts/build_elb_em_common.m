% build_elb_em_common.m (2026-11-12): common-sample version of the ELB panel of build_section4_figures.m.
% Input 6_extended_elb/elb_em_paths_common.csv (elb_em_paths_common.jl; Updated, ELB, E+I all estimated on 1966-2025).
% Output: paper repository Figures/fig_elb_em_common.pdf.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..')); NSP_ = config(); out  = NSP_.FIG_DIR;
grey = [0.55 0.55 0.55]; blue = [0.00 0.30 0.65]; orange = [0.85 0.40 0.00];
E = readtable(fullfile(root, '6_extended_elb', 'elb_em_paths_common.csv'));
f = figure('Units', 'centimeters', 'Position', [2 2 16 7], 'Color', 'w'); hold on; box off;
yr = @(t) 1966 + (t - 1) / 4;
patch([yr(173) yr(200) yr(200) yr(173)], [-3 -3 3 3], [0.9 0.9 0.9], 'EdgeColor', 'none');
specs = {'Updated', grey; 'ELB', orange; 'E+I', blue}; h = gobjects(3, 1);
for k = 1:3
    r = strcmp(E.spec, specs{k, 1}); t = yr(E.t(r));
    if k < 3, fill([t; flipud(t)], [E.p05(r); flipud(E.p95(r))], specs{k, 2}, 'FaceAlpha', 0.25, 'EdgeColor', 'none'); end
    h(k) = plot(t, E.p50(r), 'Color', specs{k, 2}, 'LineWidth', 1.5);
    if k == 3, set(h(k), 'LineStyle', '--'); end
end
yline(0, 'k'); xlim([2007 2020]); ylim([-3 3]); set(gca, 'FontSize', 8);
ylabel('standard deviations', 'FontSize', 8);
legend(h, {'Updated (no narrative prior)', 'ELB sign prior', 'ELB and inflation-response prior'}, 'Location', 'northeast', 'FontSize', 7, 'Box', 'off');
exportgraphics(f, fullfile(out, 'fig_elb_em_common.pdf'), 'ContentType', 'vector'); close(f);
fprintf('==ELB EM FIG DONE==\n');
