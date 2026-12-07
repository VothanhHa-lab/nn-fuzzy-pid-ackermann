function R = verify_port_no_simulink(scen, ctrl, seed, nzfile)
%VERIFY_PORT_NO_SIMULINK  Same closed loop as the Simulink model, written as a
%   plain MATLAB loop (RK4, h = 2 ms, controller every 10 ms).  Used to check
%   nnfpid_controller.m / nnfpid_plant.m against the Python reference.
%   With nzfile = 'py_noise_seed1.mat' the Python noise sequence is replayed,
%   so the result must match the paper's seed-1 value.
if nargin < 3, seed = 1; end
[Pn, Pt, Gc, Sc, Sp, SIM] = setup_scenario(scen, ctrl, seed, true);
clear nnfpid_controller            % reset persistent controller state
steps = round(SIM.T / SIM.Ts); h = 0.002; nsub = round(SIM.Ts / h);
if nargin >= 4 && ~isempty(nzfile)
    Z = load(nzfile); NZ = Z.NZ.(scen);
else
    rng(seed); NZ = randn(steps, 6);
end
x = SIM.x0; ey = zeros(steps, 1); tt = zeros(steps, 1); j = 1; nend = steps;
for k = 1:steps
    tk = (k - 1) * SIM.Ts;
    u = nnfpid_controller(x, NZ(k, :)', tk, Pn, Gc, Sc);
    for q = 1:nsub
        k1 = nnfpid_plant(x, u, tk, Pt, Sp);
        k2 = nnfpid_plant(x + 0.5 * h * k1, u, tk, Pt, Sp);
        k3 = nnfpid_plant(x + 0.5 * h * k2, u, tk, Pt, Sp);
        k4 = nnfpid_plant(x + h * k3, u, tk, Pt, Sp);
        x = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
    end
    lo = max(1, j - 30); hi = min(Sc.n, j + 399);
    [~, ix] = min((Sc.px(lo:hi) - x(1)) .^ 2 + (Sc.py(lo:hi) - x(2)) .^ 2); j = lo + ix - 1;
    ps = Sc.ppsi(j);
    ey(k) = -(x(1) - Sc.px(j)) * sin(ps) + (x(2) - Sc.py(j)) * cos(ps); tt(k) = tk;
    if Sc.ps(j) > SIM.s_end - 5 || ~all(isfinite(x)) || abs(x(6)) > 3
        nend = k; break
    end
end
ey = ey(1:nend); tt = tt(1:nend); msk = tt >= 1;
R.lat_rmse = sqrt(mean(ey(msk) .^ 2)); R.lat_max = max(abs(ey(msk)));
fprintf('%-4s %-8s seed %d (no Simulink): RMSE %.6f m, max %.6f m\n', scen, ctrl, seed, R.lat_rmse, R.lat_max);
end
