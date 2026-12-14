U = fullfile(pwd, '..', '..');
pr = load(fullfile(U, '1_irf_matching', 'step2_estimate_sw07_with_irf_prior', 'sw07_prior_irf_analysis', 'Output', 'sw07_prior_irf_analysis_results.mat'), 'oo_');
R = pr.oo_.prior_function_results; x = R{1,1}; disp(size(x)); disp(x(:, 1:6));
n = 0; ypos = 0; ysumpos = 0; psumpos = 0; s = [];
for i = 1:size(R,1)
  x = R{i,1}; if isscalar(x) || any(isnan(x(:))), continue; end
  n = n + 1; ypos = ypos + any(x(1,1:8) > 0); ysumpos = ysumpos + (sum(x(1,1:12)) > 0); psumpos = psumpos + (sum(x(2,1:12)) > 0);
  s(end+1) = sum(-x(1,1:12))/4/sum(-x(2,1:12));
end
fprintf('n %d  y>0 within 8q %.3f  sum12 y>0 %.3f  sum12 pinf>0 %.3f  SR<0 %.3f  SR med %.3f\n', n, ypos/n, ysumpos/n, psumpos/n, mean(s<0), median(s));
fprintf('impact robs median %.4f, impact y median %.4f, impact pinf median %.4f\n', median(cellfun(@(z) z(3,1)*(~isscalar(z)), R(:,1))), median(cellfun(@(z) z(1,1)*(~isscalar(z)), R(:,1))), median(cellfun(@(z) z(2,1)*(~isscalar(z)), R(:,1))));
s2 = []; for i = 1:size(R,1), x = R{i,1}; if isscalar(x) || any(isnan(x(:))), continue; end
  a = sum(-x(1,1:12)); b = sum(-x(2,1:12)); if a > 0 && b > 0, s2(end+1) = a/4/b; end, end
fprintf('both fall: n %d (%.3f) SR12 median %.3f [%.3f %.3f]; P(SR>1.66) %.3f; P(SR>3.14) %.4f\n', numel(s2), numel(s2)/n, median(s2), prctile(s2,5), prctile(s2,95), mean(s2>1.66), mean(s2>3.14));
