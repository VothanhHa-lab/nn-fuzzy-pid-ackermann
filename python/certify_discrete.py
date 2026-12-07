"""Sampled-data certificate of the lateral loop as implemented (response to self-review M1).

Unlike Theorem 1 (continuous time, exact derivative), the closed loop here is the
discrete-time system that is actually executed every Ts = 10 ms:
  * plant: linear error model (Rajamani) + first-order steering lag, ZOH-discretised;
  * controller: integrator I_{k+1} = I_k + Ts e_k, filtered derivative
    d_k = (1-a) d_{k-1} + (a/Ts)(e_k - e_{k-1}), a = Ts/(Tf+Ts), Tf = 0.05 s,
    delta_c = ff - (Kp e_k + Ki I_k + Kd d_k), e_k = ey + l_s*epsi;
  * state X_k = [ey, dey, epsi, depsi, delta, I, d_{k-1}, e_{k-1}] (8 states).
The closed-loop matrix is affine in (Kp, Ki, Kd), so a common P over the 8 vertices
of the gain box certifies exponential stability for ANY gain sequence inside the
box (arbitrary switching):  A_v' P A_v - r^2 P <= 0, r = exp(-alpha_d Ts).
Solved per frozen parameter point (same 405-point grid as Table 4) in balanced
coordinates; each solution is verified a posteriori in the original coordinates.
"""
import itertools, json, os, sys
import numpy as np, cvxpy as cp
from scipy.linalg import expm, matrix_balance
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from avsim import P0

BASE = os.path.dirname(os.path.abspath(__file__))
G = json.load(open(os.path.join(BASE, 'gains_certified.json')))
K0 = np.array(G['lat']); LS = G['l_s']; TS = 0.01; TF = 0.05
VX = [5, 6, 7, 9, 11, 13, 15, 16.5, 18]; SC = [0.5, 0.625, 0.75, 0.875, 1.0]
RT = [0.85, 1.0, 1.15]; MS = [960, 1200, 1500]


def plant(vx, Cf, Cr, m, Iz, lf, lr, tau):
    A = np.zeros((5, 5)); B = np.zeros((5, 1))
    A[0, 1] = 1
    A[1, 1] = -(Cf + Cr) / (m * vx); A[1, 2] = (Cf + Cr) / m
    A[1, 3] = (-Cf * lf + Cr * lr) / (m * vx); A[1, 4] = Cf / m
    A[2, 3] = 1
    A[3, 1] = -(Cf * lf - Cr * lr) / (Iz * vx); A[3, 2] = (Cf * lf - Cr * lr) / Iz
    A[3, 3] = -(Cf * lf ** 2 + Cr * lr ** 2) / (Iz * vx); A[3, 4] = Cf * lf / Iz
    A[4, 4] = -1 / tau; B[4, 0] = 1 / tau
    M = np.zeros((6, 6)); M[:5, :5] = A; M[:5, 5:] = B
    Md = expm(M * TS)
    return Md[:5, :5], Md[:5, 5:]


def closed_loop(K, Phi, Gam):
    Kp, Ki, Kd = K
    a = TS / (TF + TS)
    Ce = np.array([1, 0, LS, 0, 0.0])
    # rows expressed on X = [p(5), I, d_prev, e_prev]
    e_row = np.concatenate([Ce, [0, 0, 0]])
    d_row = np.concatenate([(a / TS) * Ce, [0, 1 - a, -(a / TS)]])
    I_row = np.zeros(8); I_row[5] = 1
    u_row = Kp * e_row + Ki * I_row + Kd * d_row
    A = np.zeros((8, 8))
    A[:5, :5] = Phi; A[:5, :] -= Gam @ u_row[None, :]
    A[5, :] = I_row + TS * e_row
    A[6, :] = d_row
    A[7, :] = e_row
    return A


def vertices(vx, sc, rt, m, box=(0.8, 1.2)):
    p = P0; Iz = p['Iz'] * m / p['m']
    Phi, Gam = plant(vx, sc * p['Cf'], sc * rt * p['Cr'], m, Iz, p['lf'], p['lr'], p['tau_s'])
    return [closed_loop(K0 * np.array(s), Phi, Gam) for s in itertools.product(box, repeat=3)]


def certify(As, alpha):
    """Common P for all vertices with decay alpha (1/s); returns (ok, P, margin)."""
    r2 = np.exp(-2 * alpha * TS)
    Anom = sum(As) / len(As)
    _, (sc, _) = matrix_balance(Anom, separate=True, permute=False)
    T = np.diag(sc); Ti = np.diag(1 / sc)
    Ass = [Ti @ A @ T for A in As]
    n = 8
    P = cp.Variable((n, n), symmetric=True); t = cp.Variable()
    cons = [P >> np.eye(n), P << t * np.eye(n)]
    for A in Ass:
        cons.append(cp.bmat([[r2 * P, A.T @ P], [P @ A, P]]) >> 1e-9 * np.eye(2 * n))
    try:
        cp.Problem(cp.Minimize(t), cons).solve(solver='CLARABEL')
    except Exception:
        return False, None, np.inf
    if P.value is None:
        return False, None, np.inf
    Ps = 0.5 * (P.value + P.value.T)
    Po = Ti.T @ Ps @ Ti
    lam = np.max(np.linalg.eigvalsh(Po))
    marg = max(np.max(np.linalg.eigvalsh(A.T @ Po @ A - r2 * Po)) / lam for A in As)
    ok = np.min(np.linalg.eigvalsh(Po)) > 0 and marg <= 1e-10
    return ok, Po, marg


def max_alpha(As, hi=1.0, tol=0.002):
    ok, P, _ = certify(As, 0.0)
    if not ok:
        return 0.0, False
    lo = 0.0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if certify(As, mid)[0]:
            lo = mid
        else:
            hi = mid
    return lo, True


if __name__ == '__main__':
    import pandas as pd
    rows = []
    for vx, sc, rt, m in itertools.product(VX, SC, RT, MS):
        As = vertices(vx, sc, rt, m)
        rho = max(max(abs(np.linalg.eigvals(A))) for A in As)
        a, ok = max_alpha(As)
        rows.append(dict(vx=vx, sc=sc, rt=rt, m=m, feasible=ok, alpha_max=a, max_vertex_radius=rho))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(BASE, '..', 'results', 'certificate_discrete.csv'), index=False)
    print('feasible', int(df.feasible.sum()), 'of', len(df))
    print(df.alpha_max.describe())
