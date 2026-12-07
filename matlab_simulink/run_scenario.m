function R = run_scenario(scen, ctrl, seed, aw, doplot)
%RUN_SCENARIO  Simulate one scenario/controller with nnfpid_ackermann.slx.
%   R = run_scenario('S4b', 'NNFPID')            % seed 1, anti-windup on, plot
%   R = run_scenario('S6', 'PID', 1, false)      % S6 without anti-windup
%   Returns lateral RMSE / max error (true state, t >= 1 s, as in the paper),
%   RMS steering rate, and the logs.
if nargin < 3, seed = 1; end
if nargin < 4, aw = true; end
if nargin < 5, doplot = true; end
mdl = 'nnfpid_ackermann';
if ~exist([mdl '.slx'], 'file'), build_nnfpid_model(mdl); end
[Pn, Pt, Gc, Sc, Sp, SIM] = setup_scenario(scen, ctrl, seed, aw);
% make the variables visible to the block parameters
assignin('base', 'Pn', Pn); assignin('base', 'Pt', Pt); assignin('base', 'Gc', Gc);
assignin('base', 'Sc', Sc); assignin('base', 'Sp', Sp); assignin('base', 'SIM', SIM);
load_system(mdl);
out = sim(mdl);
lx = out.get('log_x'); ld = out.get('log_dbg');
t = lx.time; X = squeeze(lx.signals.values);
if size(X, 1) ~= numel(t), X = X'; end
D = squeeze(ld.signals.values); if size(D, 1) ~= numel(t), D = D'; end
% true lateral error from the noise-free state (as in avsim.simulate)
n = numel(t); ey = zeros(n, 1); s = zeros(n, 1); j = 1; nend = n;
for k = 1:n
    j = proj(Sc, X(k, 1), X(k, 2), j);
    ps = Sc.ppsi(j);
    ey(k) = -(X(k, 1) - Sc.px(j)) * sin(ps) + (X(k, 2) - Sc.py(j)) * cos(ps);
    s(k) = Sc.ps(j);
    if s(k) > SIM.s_end - 5 || ~all(isfinite(X(k, :))) || abs(X(k, 6)) > 3
        nend = k; break
    end
end
t = t(1:nend); ey = ey(1:nend); X = X(1:nend, :); D = D(1:nend, :);
msk = t >= 1.0;
R.scenario = scen; R.ctrl = ctrl; R.seed = seed;
R.lat_rmse = sqrt(mean(ey(msk) .^ 2));
R.lat_max = max(abs(ey(msk)));
R.steer_rate_rms_dps = rad2deg(sqrt(mean((diff(X(:, 7)) / SIM.Ts) .^ 2)));
R.diverged = ~all(isfinite(X(end, :))) || abs(X(end, 6)) > 3;
R.t = t; R.ey = ey; R.X = X; R.dbg = D;
fprintf('%-4s %-8s seed %d: lateral RMSE %.4f m, max %.4f m, steering rate %.1f deg/s\n', ...
    scen, ctrl, seed, R.lat_rmse, R.lat_max, R.steer_rate_rms_dps);
if doplot
    figure('Name', sprintf('%s %s', scen, ctrl));
    subplot(3, 1, 1); plot(t, ey); grid on; ylabel('e_y (m)'); title(sprintf('%s, %s, seed %d', scen, ctrl, seed));
    subplot(3, 1, 2); plot(t, rad2deg(X(:, 7))); grid on; ylabel('\delta (deg)');
    subplot(3, 1, 3);
    if Sc.mode >= 2 && Sc.mode <= 4
        K0 = Gc.lat(:)';
        plot(t, D(:, 3:5) ./ K0); hold on; plot(t, 1 + Gc.ff.dkus * D(:, 6) / Gc.ff.kus0, 'k');
        yline(Gc.Kbox_lat(1), ':'); yline(Gc.Kbox_lat(2), ':');
        legend('K_p/K_{p0}', 'K_i/K_{i0}', 'K_d/K_{d0}', 'K_{us}/K_{us,0}', 'Location', 'best');
        ylabel('gain / nominal');
    else
        plot(t, X(:, 4)); ylabel('v_x (m/s)');
    end
    grid on; xlabel('t (s)');
end
end

function j = proj(Sc, Xp, Yp, j0)
lo = max(1, j0 - 30); hi = min(Sc.n, j0 + 399);
[~, ix] = min((Sc.px(lo:hi) - Xp) .^ 2 + (Sc.py(lo:hi) - Yp) .^ 2);
j = lo + ix - 1;
end
