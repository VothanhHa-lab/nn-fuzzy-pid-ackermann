function dx = nnfpid_plant(x, u, tk, Pt, Sp)
%NNFPID_PLANT  State derivative of the evaluation plant (port of avsim.plant_deriv).
%   3-DOF single-track model, Pacejka lateral tyres scaled by mu, first-order
%   steering actuator with angle/rate limits, first-order traction-force lag,
%   rolling/aerodynamic/grade resistance, lateral crosswind force.
%   x  = [X Y psi vx vy r delta Fx]',  u = [delta_cmd; Fx_cmd]
%   tk = time held at the last control instant (disturbances and mass change
%        are updated at the control rate, as in the Python reference).
%#codegen
m = Pt.m; Iz = Pt.Iz;
if Sp.mass_t >= 0 && tk >= Sp.mass_t                 % unannounced mass change (S2)
    m = Sp.mass_new; Iz = Pt.Iz * m / Pt.m;
end
lf = Pt.lf; lr = Pt.lr; g = Pt.g;
psi = x(3); vx = x(4); vy = x(5); r = x(6); d = x(7); Fx = x(8);
vxs = max(vx, 1.0);
af = d - atan2(vy + lf * r, vxs);
ar = -atan2(vy - lr * r, vxs);
Fzf = m * g * lr / (lf + lr); Fzr = m * g * lf / (lf + lr);
Fyf = pacejka(af, Pt.Cf, Fzf, Pt.mu, Pt.Cp, Pt.Ep);
Fyr = pacejka(ar, Pt.Cr, Fzr, Pt.mu, Pt.Cp, Pt.Ep);
Fw = 0;
if Sp.gust_F ~= 0
    Fw = ramp_gust(tk, Sp.gust_t0, Sp.gust_t1, Sp.gust_F, 1.0);
end
slope = 0;
if tk >= Sp.slope_t0 && tk <= Sp.slope_t1
    slope = Sp.slope;
end
Fres = Pt.f_roll * m * g * double(vx > 0.1) + 0.5 * Pt.rho_air * Pt.CdA * vx * vx + m * g * sin(slope);
dvx = (Fx - Fyf * sin(d) - Fres) / m + vy * r;
dvy = (Fyf * cos(d) + Fyr + Fw) / m - vx * r;
dr = (lf * Fyf * cos(d) - lr * Fyr + Pt.x_wind * Fw) / Iz;
dd = (min(max(u(1), -Pt.delta_max), Pt.delta_max) - d) / Pt.tau_s;
dd = min(max(dd, -Pt.delta_rate), Pt.delta_rate);
Fxlim = 0.9 * Pt.mu * m * g;
dFx = (min(max(u(2), -Fxlim), Fxlim) - Fx) / Pt.tau_x;
dx = [vx * cos(psi) - vy * sin(psi);
      vx * sin(psi) + vy * cos(psi);
      r; dvx; dvy; dr; dd; dFx];
end

function F = pacejka(alpha, Ca, Fz, mu, Cp, Ep)
D = mu * Fz;
B = Ca / (Cp * D);
Ba = B * alpha;
F = D * sin(Cp * atan(Ba - Ep * (Ba - atan(Ba))));
end

function F = ramp_gust(t, t0, t1, Fmax, tr)
F = 0;
if t < t0 || t > t1
    return
end
if t < t0 + tr
    F = Fmax * 0.5 * (1 - cos(pi * (t - t0) / tr));
elseif t > t1 - tr
    F = Fmax * 0.5 * (1 - cos(pi * (t1 - t) / tr));
else
    F = Fmax;
end
end
