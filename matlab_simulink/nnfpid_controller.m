function [u, dbg] = nnfpid_controller(xk, nz, tk, Pn, Gc, Sc)
%NNFPID_CONTROLLER  One 10-ms step of the controllers of EGYR-D-26-00675 (revision).
%   Line-by-line port of avsim.py (PIDCore, NNTuner, fuzzy layer, feed-forward,
%   SMC).  Called from the MATLAB Function block "Controller" of
%   nnfpid_ackermann.slx.  Code-generation compatible.
%
%   xk  : true plant state (8x1) sampled every Ts  [X Y psi vx vy r delta Fx]
%   nz  : standard-normal noise (6x1); measurement = xk(1:6) + Sc.sig .* nz
%   tk  : time of the sample (s)
%   Pn  : nominal vehicle parameters known to the controller
%   Gc  : controller gains (from nnfpid_data.mat, field G)
%   Sc  : scenario data (path, speed profile, controller mode, NN init)
%   u   : [steering command (rad); traction force command (N)]
%   dbg : [ey; epsi; Kp; Ki; Kd; theta_us; theta_tp; Kp_speed]
%
%   Sc.mode: 1 PID, 2 Fuzzy-PID, 3 NN-F-PID-g (gain adaptation only),
%            4 NN-Fuzzy-PID (proposed), 5 SMC, 6 LTV-MPC (lateral) + PID speed loop.
%#codegen
persistent st
if isempty(st)
    st = local_init(Gc, Sc);
end
Ts = Sc.Ts;
meas = xk(1:6) + nz(:) .* Sc.sig(:);
Xm = meas(1); Ym = meas(2); psim = meas(3); vm = meas(4);
st.j = path_project(Sc, Xm, Ym, st.j);
[ey, epsi, kap, s] = path_errors(Sc, Xm, Ym, psim, st.j);
vr = vref_at(Sc, tk);
if st.k > 0
    aff = (vr - st.vref_prev) / Ts;
else
    aff = 0;
end
st.vref_prev = vr; st.k = st.k + 1;
aff = min(max(aff, Pn.a_min), Pn.a_max);      % reference feed-forward within actuator range
ev = vr - vm;
if Sc.mode <= 4
    bss = 0;
    if Gc.beta_ff > 0                          % steady-state sideslip compensation
        bss = kap * (Pn.lr - Pn.lf * Pn.m * vm * vm / (Pn.L * Pn.Cr));
    end
    ec = ey + Gc.l_s * (epsi + bss);
    sched = [min(vm / 25, 1); max(-1, min(1, Pn.L * kap / tan(Pn.delta_max)))];
    [dcmd, st.lat, st.nnL] = pid_step(st.lat, st.nnL, ec, sched, 1, Sc.mode, 1, Sc.aw, s, vm, aff, Pn, Gc, Sc, 1, -1);
    [a,    st.lon, st.nnV] = pid_step(st.lon, st.nnV, ev, sched, 2, Sc.mode, 1, Sc.aw, s, vm, aff, Pn, Gc, Sc, -1, 1);
    dbg = [ey; epsi; st.lat.K; st.lat.thff; st.lon.K(1)];
elseif Sc.mode == 6
    % LTV-MPC steering (avsim.LTVMPC), measured lateral velocity and yaw rate
    dey = meas(5) + vm * sin(epsi);
    depsi = meas(6) - vm * kap;
    xs = [ey; dey; epsi; depsi; xk(7)];
    N = 20;
    w = zeros(N, 1);
    for i = 1:N
        w(i) = vm * kappa_at(Sc, s + vm * Gc.mpc.Tp * (i - 1));
    end
    [dcmd, st.mpc] = ltv_mpc_step(st.mpc, xs, vm, w, Pn, Gc.mpc);
    % speed loop: plain PID with the reference feed-forward only, anti-windup always on
    [a, st.lon, st.nnV] = pid_step(st.lon, st.nnV, ev, [0; 0], 2, 1, 0, 1, s, vm, aff, Pn, Gc, Sc, -1, 1);
    dbg = [ey; epsi; 0; 0; 0; 0; 0; st.lon.K(1)];
else
    dcmd = smc_lat(ey, epsi, kap, vm, Pn, Gc);
    [a, st.smcI] = smc_lon(ev, aff, st.smcI, Pn, Gc, Ts);
    dbg = [ey; epsi; 0; 0; 0; 0; 0; 0];
end
u = [dcmd; Pn.m * a];
end

% ------------------------------------------------------------------ state
function st = local_init(Gc, Sc)
st.j = 1; st.k = 0; st.vref_prev = Sc.vv(1); st.smcI = 0;
st.lat = core_init(Gc.lat(:));
st.lon = core_init(Gc.lon(:));
st.nnL = nn_init(Sc.W1L, Sc.nout);
st.nnV = nn_init(Sc.W1V, Sc.nout);
st.mpc = ltv_mpc_init();
end

function m = ltv_mpc_init()
m.uprev = 0; m.x = zeros(20, 1); m.y = zeros(40, 1); m.rho = 0.1;
end

function c = core_init(K0)
c.K0 = K0; c.I = 0; c.eprev = 0; c.started = false; c.de = 0;
c.scf = ones(3, 1); c.K = K0; c.thff = zeros(2, 1);
end

function nn = nn_init(W1, nout)
nn.W1 = W1; nn.W10 = W1; nn.b1 = zeros(10, 1);
nn.W2 = zeros(5, 10); nn.b2 = zeros(5, 1);          % rows 4-5 stay zero when nout = 3
nn.xi = zeros(5, 1); nn.h = zeros(10, 1); nn.o = zeros(5, 1); nn.nout = nout;
end

% ------------------------------------------------------------- PID core
function [out, c, nn] = pid_step(c, nn, e, sched, loop, md, ffmode, aw, s, vm, aff, Pn, Gc, Sc, s_plant, s_u)
% md: 1 PID, 2 Fuzzy-PID, 3/4 NN-Fuzzy-PID; ffmode 1: model feed-forward, 0: ff = aff
Ts = Sc.Ts;
if loop == 1
    Ge = Gc.Ge_lat; Gde = Gc.Gde_lat; GI = Gc.GI_lat;
    umin = -Pn.delta_max; umax = Pn.delta_max; kb = Gc.Kbox_lat;
else
    Ge = Gc.Ge_lon; Gde = Gc.Gde_lon; GI = Gc.GI_lon;
    umin = Pn.a_min; umax = Pn.a_max; kb = Gc.Kbox_lon;
end
if ~c.started
    c.eprev = e; c.started = true;
end
a = Ts / (Gc.Tf + Ts);                                   % filtered derivative
c.de = (1 - a) * c.de + a * (e - c.eprev) / Ts; c.eprev = e;
E = e / Ge; EC = c.de / Gde;
scale = ones(3, 1); thff = zeros(2, 1);
if md >= 2 && md <= 4                                    % fuzzy gain schedule
    scale = scale + Gc.rhoF * fuzzy_out(E, EC, Sc.RULES);
end
if md >= 3 && md <= 4                                    % neural correction
    xi = [sat1(E); sat1(EC); sat1(c.I / GI); sched(1); sched(2)];
    [th, nn] = nn_forward(nn, xi, Gc.nn_rhoN);
    scale = scale + th(1:3);
    if nn.nout >= 5
        thff = th(4:5) / Gc.nn_rhoN;
    end
end
if ffmode == 0
    ff = aff; dff = zeros(2, 1);
elseif loop == 1
    [ff, dff] = steer_ff(thff, s, vm, Pn, Gc, Sc);
else
    [ff, dff] = speed_ff(thff, vm, aff, Pn, Gc);
end
if Gc.Tsch > 0 && ffmode == 1                            % low-pass filter on the schedule
    b = Ts / (Gc.Tsch + Ts); c.scf = (1 - b) * c.scf + b * scale; scale = c.scf;
end
K = c.K0 .* min(max(scale, kb(1)), kb(2));               % projection onto the certified box
c.K = K; c.thff = thff;
u_un = K(1) * e + K(2) * c.I + K(3) * c.de;
out_un = ff + s_u * u_un;
out = min(max(out_un, umin), umax);
if aw > 0                                                % back-calculation anti-windup
    c.I = c.I + Ts * (e + s_u * (out - out_un) / (max(K(2), 1e-6) * Gc.Tt));
else
    c.I = c.I + Ts * e;
end
if md >= 3 && md <= 4
    x = [e; c.I; c.de] ./ [Ge; GI; Gde];
    nn = nn_update(nn, e / Ge, x, s_plant * s_u, s_plant * dff, Gc);
end
end

function y = sat1(x)
y = max(-1, min(1, x));
end

% ---------------------------------------------------------- fuzzy layer
function f = fuzzy_out(E, EC, R)
c = linspace(-1, 1, 7)';
me = max(0, 1 - 3 * abs(sat1(E) - c));
mc = max(0, 1 - 3 * abs(sat1(EC) - c));
w = me * mc';                                            % rows: E, columns: EC
f = zeros(3, 1);
for j = 1:3
    Rj = reshape(R(j, :, :), 7, 7);
    f(j) = sum(sum(Rj .* w)) / sum(w(:));
end
end

% ------------------------------------------------------------ NN layer
function [th, nn] = nn_forward(nn, xi, rhoN)
nn.xi = xi;
nn.h = tanh(nn.W1 * xi + nn.b1);
nn.o = tanh(nn.W2 * nn.h + nn.b2);
th = rhoN * nn.o;
end

function nn = nn_update(nn, en, x, sgn, dff, Gc)
g = zeros(5, 1);
if abs(en) >= Gc.nn_dz                                   % dead-zone
    g(1:3) = en * sgn * x;
    if nn.nout >= 5
        g(4:5) = en * dff * (Gc.nn_eta_ff / Gc.nn_eta);
    end
end
nrm = 1 + nn.xi' * nn.xi;
go = g * Gc.nn_rhoN .* (1 - nn.o .^ 2);
gW2 = go * nn.h'; gb2 = go;
gh = (nn.W2' * go) .* (1 - nn.h .^ 2);
gW1 = gh * nn.xi'; gb1 = gh;
eta = Gc.nn_eta / nrm; es = Gc.nn_eta * Gc.nn_sigma;
nn.W2 = nn.W2 - (eta * gW2 + es * nn.W2);
nn.b2 = nn.b2 - (eta * gb2 + es * nn.b2);
nn.W1 = nn.W1 - (eta * gW1 + es * (nn.W1 - nn.W10));
nn.b1 = nn.b1 - (eta * gb1 + es * nn.b1);
n1 = norm(nn.W1, 'fro'); if n1 > Gc.nn_Wmax, nn.W1 = nn.W1 * (Gc.nn_Wmax / n1); end
n2 = norm(nn.W2, 'fro'); if n2 > Gc.nn_Wmax, nn.W2 = nn.W2 * (Gc.nn_Wmax / n2); end
end

% -------------------------------------------------------- feed-forward
function [ff, dff] = steer_ff(th, s, vm, Pn, Gc, Sc)
F = Gc.ff;
tp = max(0, F.tp0 + F.dtp * th(2));
kus = F.kus0 + F.dkus * th(1);
kp = kappa_at(Sc, s + vm * tp); v2 = vm * vm;
ff = atan(Pn.L * kp) + kus * v2 * kp;
d0 = F.dkus * v2 * kp;
d1 = (Pn.L / (1 + (Pn.L * kp) ^ 2) + kus * v2) * dkappa_at(Sc, s + vm * tp) * vm * F.dtp;
dff = [d0; d1] / F.nrm_lat;
end

function [ff, dff] = speed_ff(th, vm, aff, Pn, Gc)
F = Gc.ff;
ares = Pn.f_roll * Pn.g + 0.5 * Pn.rho_air * Pn.CdA * vm * vm / Pn.m;
ff = (1 + F.dm * th(1)) * aff + (1 + F.dres * th(2)) * ares;
dff = [F.dm * aff; F.dres * ares] / F.nrm_lon;
end

% ------------------------------------------------------------------ SMC
function d = smc_lat(ey, epsi, kap, v, Pn, Gc)
q = Gc.smc_lat; v = max(v, 1);
s = v * sin(epsi) + q.lam * ey;
sat = max(-1, min(1, s / q.phi));
rdes = v * kap - (q.lam * v * sin(epsi) + q.eta * sat + q.k * s) / (v * max(cos(epsi), 0.2));
d = atan(Pn.L * rdes / v);
d = max(-Pn.delta_max, min(Pn.delta_max, d));
end

function [a, I] = smc_lon(ev, aff, I, Pn, Gc, Ts)
q = Gc.smc_lon;
s = ev + q.lam * I;
aun = aff + q.lam * ev + q.eta * max(-1, min(1, s / q.phi)) + q.k * s;
a = max(Pn.a_min, min(Pn.a_max, aun));
if a == aun
    I = I + Ts * ev;                                     % conditional integration
end
end

% ---------------------------------------------------------------- path
function j = path_project(Sc, X, Y, j0)
lo = max(1, j0 - 30); hi = min(Sc.n, j0 + 399);
best = inf; j = lo;
for i = lo:hi
    d = (Sc.px(i) - X) ^ 2 + (Sc.py(i) - Y) ^ 2;
    if d < best
        best = d; j = i;
    end
end
end

function [ey, epsi, kap, s] = path_errors(Sc, X, Y, psi, j)
ps = Sc.ppsi(j);
ey = -(X - Sc.px(j)) * sin(ps) + (Y - Sc.py(j)) * cos(ps);
epsi = mod(psi - ps + pi, 2 * pi) - pi;
kap = Sc.pk(j); s = Sc.ps(j);
end

function k = kappa_at(Sc, s)
j = min(Sc.n, max(1, round(s / Sc.ds) + 1));
k = Sc.pk(j);
end

function dk = dkappa_at(Sc, s)
j = min(Sc.n - 2, max(1, round(s / Sc.ds))) + 1;
dk = (Sc.pk(j + 1) - Sc.pk(j - 1)) / (2 * Sc.ds);
end

function v = vref_at(Sc, t)
v = Sc.vv(1);
for i = 1:numel(Sc.vt)
    if t >= Sc.vt(i)
        v = Sc.vv(i);
    end
end
end
