function E = make_figS6(datafile, outname)
%MAKE_FIGS6  Redraw Fig. S6 (Simscape Multibody model vs coordinate-based model)
%   from logged simulation data, with correct axes, and compute the RMS
%   deviations quoted in Section 2.3 of the manuscript.
%
%   E = make_figS6('S6_data.mat')            % writes figS6.pdf and figS6.png
%   E = make_figS6('S6_data.mat', 'figS6')
%
%   S6_data.mat must contain the logs of the two models for the same
%   manoeuvre (column vectors, SI units):
%     tA, vA, FA, TA   Simscape Multibody model: time (s), longitudinal
%                      velocity (m/s), friction force (N), torque (N m)
%     tB, vB, FB, TB   coordinate-based model, same signals
%   Optional: rA, rB   yaw rate (rad/s), if both models log it.
%   See README_S6.md for how to obtain these vectors from your Simulink runs.
%
%   RMS deviation (%) = 100 * rms(B - A) / rms(A), with B interpolated on tA.
if nargin < 2, outname = 'figS6'; end
D = load(datafile);
need = {'tA', 'vA', 'FA', 'TA', 'tB', 'vB', 'FB', 'TB'};
for i = 1:numel(need)
    if ~isfield(D, need{i}), error('make_figS6: %s is missing in %s', need{i}, datafile); end
end
tA = D.tA(:);
ip = @(y) interp1(D.tB(:), y(:), tA, 'linear', NaN);
sig = {'vA', 'vB', 'Longitudinal velocity (m/s)';
       'FA', 'FB', 'Friction force (N)';
       'TA', 'TB', 'Torque (N m)'};
E = struct();
for i = 1:3
    a = D.(sig{i, 1})(:); b = ip(D.(sig{i, 2}));
    ok = isfinite(a) & isfinite(b);
    E.(sig{i, 1}(1)) = 100 * sqrt(mean((b(ok) - a(ok)) .^ 2)) / sqrt(mean(a(ok) .^ 2));
end
if isfield(D, 'rA') && isfield(D, 'rB')
    a = D.rA(:); b = ip(D.rB); ok = isfinite(a) & isfinite(b);
    E.r = 100 * sqrt(mean((b(ok) - a(ok)) .^ 2)) / sqrt(mean(a(ok) .^ 2));
end
fprintf('RMS deviation, coordinate-based vs Simscape: velocity %.2f %%, friction force %.2f %%, torque %.2f %%\n', ...
    E.v, E.F, E.T);
if isfield(E, 'r'), fprintf('RMS deviation, yaw rate: %.2f %%\n', E.r); end

% ---- figure: three stacked panels, one time axis, 89 mm wide (one column)
col = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];
f = figure('Units', 'centimeters', 'Position', [2 2 8.9 11], 'Color', 'w');
for i = 1:3
    ax = subplot(3, 1, i);
    a = D.(sig{i, 1})(:); b = D.(sig{i, 2})(:);
    plot(tA, a, '-', 'Color', col(i, :), 'LineWidth', 1.2); hold on
    plot(D.tB(:), b, '--', 'Color', 'k', 'LineWidth', 1.0);
    lo = min([a; b]); hi = max([a; b]); pad = 0.08 * max(hi - lo, eps);
    ylim([lo - pad, hi + pad]);                     % limits from the data
    xlim([tA(1), tA(end)]);
    ylabel(sig{i, 3});
    set(ax, 'FontSize', 8, 'TickDir', 'out', 'Box', 'off');
    grid on
    if i == 1
        legend({'Simscape Multibody', 'Coordinate-based model'}, 'Location', 'best', 'Box', 'off', 'FontSize', 7);
    end
    if i < 3
        set(ax, 'XTickLabel', []);
    else
        xlabel('Time (s)');
    end
end
if exist('exportgraphics', 'file')
    exportgraphics(f, [outname '.pdf'], 'ContentType', 'vector');
    exportgraphics(f, [outname '.png'], 'Resolution', 600);
else
    print(f, [outname '.pdf'], '-dpdf'); print(f, [outname '.png'], '-dpng', '-r600');
end
fprintf('Saved %s.pdf and %s.png\n', outname, outname);
end
