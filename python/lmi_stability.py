"""
Polytopic/gridded Lyapunov (common quadratic) certificate for the lateral
closed loop of the PID-family controllers with gains confined (by projection)
to the box K0*[s_lo, s_hi]^3.  Linear error model (Rajamani) + steering lag,
tyre nonlinearity represented by secant cornering stiffness in [gamma*C, C].
Finds P > 0 with  A_i^T P + P A_i + 2 alpha P <= 0  for every grid point i.
"""
import itertools, numpy as np, cvxpy as cp

def A_cl(K, ls, vx, Cf, Cr, m, Iz, lf, lr, tau):
    Kp, Ki, Kd = K
    # state z = [I, ey, dey, epsi, depsi, delta]
    A = np.zeros((6, 6))
    A[0, 1] = 1.0; A[0, 3] = ls                               # dI/dt = ec
    A[1, 2] = 1.0
    A[2, 2] = -(Cf + Cr) / (m * vx); A[2, 3] = (Cf + Cr) / m
    A[2, 4] = (-Cf * lf + Cr * lr) / (m * vx); A[2, 5] = Cf / m
    A[3, 4] = 1.0
    A[4, 2] = -(Cf * lf - Cr * lr) / (Iz * vx); A[4, 3] = (Cf * lf - Cr * lr) / Iz
    A[4, 4] = -(Cf * lf ** 2 + Cr * lr ** 2) / (Iz * vx); A[4, 5] = Cf * lf / Iz
    # delta_c = -(Kp*(ey+ls*epsi) + Ki*I + Kd*(dey+ls*depsi)) (+ feedforward in w)
    row = np.zeros(6)
    row[0] = -Ki; row[1] = -Kp; row[3] = -Kp * ls; row[2] = -Kd; row[4] = -Kd * ls
    A[5, :] = row / tau; A[5, 5] += -1.0 / tau
    return A

def E_dist(vx, Cf, Cr, m, Iz, lf, lr, tau, L, xw):
    # w = [psidot_des, F_wind]; feedforward delta_ff = L*psidot_des/vx (small angle)
    E = np.zeros((6, 2))
    E[2, 0] = -(Cf * lf - Cr * lr) / (m * vx) - vx
    E[4, 0] = -(Cf * lf ** 2 + Cr * lr ** 2) / (Iz * vx)
    E[5, 0] = L / (vx * tau)
    E[2, 1] = 1.0 / m; E[4, 1] = xw / Iz
    return E

def grid(p, K0, ls, s_box, vx_set, cs_set, m_set):
    out = []
    for vx, cf, cr, m in itertools.product(vx_set, cs_set, cs_set, m_set):
        Iz = p['Iz'] * m / p['m']
        for sv in itertools.product(*[s_box] * 3):
            K = np.array(K0) * np.array(sv)
            out.append(dict(A=A_cl(K, ls, vx, cf * p['Cf'], cr * p['Cr'], m, Iz, p['lf'], p['lr'], p['tau_s']),
                            E=E_dist(vx, cf * p['Cf'], cr * p['Cr'], m, Iz, p['lf'], p['lr'], p['tau_s'], p['L'], p['x_wind']),
                            info=(vx, cf, cr, m, sv)))
    return out

def feasible(G, alpha, solver='CLARABEL'):
    n = 6
    P = cp.Variable((n, n), symmetric=True)
    cons = [P >> np.eye(n)]
    for g in G:
        A = g['A']
        cons.append(A.T @ P + P @ A + 2 * alpha * P << -1e-6 * np.eye(n))
    prob = cp.Problem(cp.Minimize(cp.trace(P)), cons)
    try:
        prob.solve(solver=solver)
    except Exception:
        return None
    if prob.status in ('optimal', 'optimal_inaccurate'):
        return P.value
    return None

def max_alpha(G, hi=3.0, tol=0.01):
    # quick necessary check: every vertex Hurwitz
    worst = max(np.max(np.linalg.eigvals(g['A']).real) for g in G)
    if worst >= 0:
        return 0.0, None, worst
    lo = 0.0; Pbest = feasible(G, 0.0)
    if Pbest is None:
        return 0.0, None, worst
    hi = min(hi, -worst)
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        P = feasible(G, mid)
        if P is None: hi = mid
        else: lo, Pbest = mid, P
    return lo, Pbest, worst

def uub_bound(P, alpha, G, wbar):
    lmin, lmax = np.linalg.eigvalsh(P)[[0, -1]]
    PE = max(np.linalg.norm(P @ g['E'], 2) for g in G)
    return dict(lam_min=lmin, lam_max=lmax, PE=PE, alpha=alpha,
                gain=PE / (alpha * lmin), radius=PE * wbar / (alpha * lmin),
                overshoot=np.sqrt(lmax / lmin))

# ---------------------------------------------------------------------------
# Longitudinal loop: z = [I_v, e_v, F_x]; e_v = v_ref - v, linearised about
# cruise (resistance slope neglected -> conservative), true mass m, nominal m0
def A_lon(K, m, m0, tau_x):
    Kp, Ki, Kd = K
    A = np.zeros((3, 3))
    A[0, 1] = 1.0
    A[1, 2] = -1.0 / m
    A[2, 0] = m0 * Ki / tau_x
    A[2, 1] = m0 * Kp / tau_x
    A[2, 2] = (-m0 * Kd / m - 1.0) / tau_x
    return A

def E_lon(m, tau_x, m0):
    # w = [dv_ref/dt - a_ff mismatch, F_dist (slope/drag)]
    E = np.zeros((3, 2)); E[1, 0] = 1.0; E[1, 1] = 1.0 / m
    return E

# Lateral grid with correlated tyre sector (front scale sc, rear = sc*ratio)
def grid_lat(p, K0, ls, box, vx_set, sc_set, ratio_set, m_set):
    out = []
    for vx, sc, rt, m in itertools.product(vx_set, sc_set, ratio_set, m_set):
        cf, cr = sc, sc * rt
        Iz = p['Iz'] * m / p['m']
        for sv in itertools.product(*[box] * 3):
            K = np.array(K0) * np.array(sv)
            out.append(dict(A=A_cl(K, ls, vx, cf * p['Cf'], cr * p['Cr'], m, Iz, p['lf'], p['lr'], p['tau_s']),
                            E=E_dist(vx, cf * p['Cf'], cr * p['Cr'], m, Iz, p['lf'], p['lr'], p['tau_s'], p['L'], p['x_wind']),
                            info=(vx, cf, cr, m, sv)))
    return out

def grid_lon(p, K0, box, m_set):
    out = []
    for m in m_set:
        for sv in itertools.product(*[box] * 3):
            K = np.array(K0) * np.array(sv)
            out.append(dict(A=A_lon(K, m, p['m'], p['tau_x']), E=E_lon(m, p['tau_x'], p['m']), info=(m, sv)))
    return out

def worst_re(G):
    return max(np.max(np.linalg.eigvals(g['A']).real) for g in G)

def feasible_n(G, alpha, n, solver='CLARABEL'):
    P = cp.Variable((n, n), symmetric=True)
    cons = [P >> np.eye(n)]
    for g in G:
        A = g['A']
        cons.append(A.T @ P + P @ A + 2 * alpha * P << 0)
    prob = cp.Problem(cp.Minimize(cp.trace(P)), cons)
    try:
        prob.solve(solver=solver)
    except Exception:
        return None
    return P.value if prob.status in ('optimal',) else None

def max_alpha_n(G, n, tol=0.005, hi=None):
    w = worst_re(G)
    if w >= 0: return 0.0, None, w
    hi = -w if hi is None else hi
    P0_ = feasible_n(G, 0.0, n)
    if P0_ is None: return 0.0, None, w
    lo, Pb = 0.0, P0_
    while hi - lo > tol:
        mid = 0.5 * (lo + hi); P = feasible_n(G, mid, n)
        if P is None: hi = mid
        else: lo, Pb = mid, P
    return lo, Pb, w
