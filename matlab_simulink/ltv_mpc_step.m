function [u, m] = ltv_mpc_step(m, x0, vx, w, Pn, C)
%LTV_MPC_STEP  Lateral LTV-MPC of the paper (port of avsim.LTVMPC).
%   Error model of Rajamani (x = [ey dey epsi depsi delta]) with the first-order
%   steering lag, zero-order-hold discretisation with prediction step C.Tp,
%   horizon N = 20, curvature preview w = vx*kappa (known disturbance),
%   hard limits on delta and on its change per step, cost
%      0.5*sum_{k=0..N} x_k'Q x_k + 0.5*R*sum u_k^2 + 0.5*Rd*sum (u_k - u_{k-1})^2,
%   with u_{-1} the previously applied command.  The QP is condensed (20
%   variables) and solved with an OSQP-type ADMM iteration written here, so no
%   toolbox is needed.  Python used OSQP (eps 1e-4); the tolerance here is
%   tighter, so commands agree to within the OSQP tolerance.
%#codegen
N = 20; nx = 5;
p = Pn; vx = max(vx, 2.0);
Cf = p.Cf; Cr = p.Cr; ms = p.m; Iz = p.Iz; lf = p.lf; lr = p.lr;
A = zeros(5); B = zeros(5, 1); E = zeros(5, 1);
A(1, 2) = 1;
A(2, 2) = -(Cf + Cr) / (ms * vx); A(2, 3) = (Cf + Cr) / ms; A(2, 4) = (-Cf * lf + Cr * lr) / (ms * vx);
A(2, 5) = Cf / ms;
A(3, 4) = 1;
A(4, 2) = -(Cf * lf - Cr * lr) / (Iz * vx); A(4, 3) = (Cf * lf - Cr * lr) / Iz;
A(4, 4) = -(Cf * lf ^ 2 + Cr * lr ^ 2) / (Iz * vx); A(4, 5) = Cf * lf / Iz;
A(5, 5) = -1 / p.tau_s; B(5) = 1 / p.tau_s;
E(2) = -(Cf * lf - Cr * lr) / (ms * vx) - vx;
E(4) = -(Cf * lf ^ 2 + Cr * lr ^ 2) / (Iz * vx);
M = zeros(7); M(1:5, 1:5) = A; M(1:5, 6) = B; M(1:5, 7) = E;
Md = expm(M * C.Tp);
Ad = Md(1:5, 1:5); Bd = Md(1:5, 6); Ed = Md(1:5, 7);
% condensed prediction x_k = Ad^k x0 + sum_j Ad^(k-1-j) (Bd u_j + Ed w_j), k = 1..N
Sx = zeros(nx * N, nx); Su = zeros(nx * N, N); Sw = zeros(nx * N, N);
Ak = eye(nx);
for k = 1:N
    Ak = Ad * Ak; Sx((k - 1) * nx + (1:nx), :) = Ak;
end
for k = 1:N
    Apow = eye(nx);
    for j = k:-1:1
        Su((k - 1) * nx + (1:nx), j) = Apow * Bd;
        Sw((k - 1) * nx + (1:nx), j) = Apow * Ed;
        Apow = Ad * Apow;
    end
end
Q = diag(C.q(:));
Qb = kron(eye(N), Q);
D = eye(N) - diag(ones(N - 1, 1), -1);
H = Su' * Qb * Su + C.r * eye(N) + C.rd * (D' * D);
H = 0.5 * (H + H');
f = Su' * Qb * (Sx * x0 + Sw * w(1:N));
f(1) = f(1) - C.rd * m.uprev;
dm = p.delta_max; dr = p.delta_rate * C.Tp;
Ac = [eye(N); D];
lo = [-dm * ones(N, 1); -dr * ones(N, 1)]; hi = [dm * ones(N, 1); dr * ones(N, 1)];
lo(N + 1) = lo(N + 1) + m.uprev; hi(N + 1) = hi(N + 1) + m.uprev;
% ---- ADMM (OSQP algorithm, sigma = 1e-6, alpha = 1.6, adaptive rho)
sigma = 1e-6; alpha = 1.6; rho = m.rho;
x = m.x; z = min(max(Ac * x, lo), hi); y = m.y;
K = H + sigma * eye(N) + rho * (Ac' * Ac);
for it = 1:4000
    xt = K \ (sigma * x - f + Ac' * (rho * z - y));
    zt = Ac * xt;
    x = alpha * xt + (1 - alpha) * x;
    zr = alpha * zt + (1 - alpha) * z;
    zn = min(max(zr + y / rho, lo), hi);
    y = y + rho * (zr - zn);
    z = zn;
    if mod(it, 10) == 0
        Ax = Ac * x; Aty = Ac' * y; Hx = H * x;
        rp = max(abs(Ax - z)); rd = max(abs(Hx + f + Aty));
        ep = 1e-7 + 1e-6 * max(max(abs(Ax)), max(abs(z)));
        ed = 1e-7 + 1e-6 * max([max(abs(Hx)), max(abs(Aty)), max(abs(f))]);
        if rp <= ep && rd <= ed
            break
        end
        if mod(it, 50) == 0                 % OSQP-style rho update
            sc = sqrt((rp / max(max(max(abs(Ax)), max(abs(z))), 1e-12)) / ...
                      (rd / max(max([max(abs(Hx)), max(abs(Aty)), max(abs(f))]), 1e-12)));
            if isfinite(sc) && (sc > 5 || sc < 0.2)
                rho = min(max(rho * sc, 1e-6), 1e6);
                K = H + sigma * eye(N) + rho * (Ac' * Ac);
            end
        end
    end
end
if all(isfinite(x))
    uopt = x(1);
else
    uopt = m.uprev;
end
u = min(max(uopt, -dm), dm);
m.uprev = u; m.x = x; m.y = y; m.rho = rho;
end
