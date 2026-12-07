"""Per-frozen-parameter LMI certificate of the lateral loop (Theorem 1, Table 4).
For each frozen (v_x, stiffness scale, front/rear ratio, mass) point, find P > 0 with
A(K_v)^T P + P A(K_v) + 2 alpha P <= 0 at all 8 gain-box vertices; solved in balanced
coordinates (scipy matrix_balance) and verified a posteriori by eigenvalues in the
original coordinates. Grid values as in Table 4 caption."""
import json
from collections import defaultdict
import numpy as np, cvxpy as cp
from scipy.linalg import matrix_balance
import lmi_stability as LS
from avsim import P0

G = json.load(open('gains_certified.json'))
K0 = G['lat']; ls = G['l_s']
vxg = [5, 6, 7, 9, 11, 13, 15, 16.5, 18]
scg = [0.5, 0.625, 0.75, 0.875, 1.0]
rtg = [0.85, 1.0, 1.15]
mg = [960, 1200, 1500]

def certify(gl, alpha, n):
    """Return (ok, P, margin). Balanced coordinates; result verified by eigenvalues."""
    Anom = sum(g['A'] for g in gl)/len(gl)
    _, (sc, perm) = matrix_balance(Anom, separate=True, permute=False)
    T = np.diag(sc); Ti = np.diag(1/sc)
    As = [Ti @ g['A'] @ T for g in gl]
    P = cp.Variable((n, n), symmetric=True); t = cp.Variable()
    cons = [P >> np.eye(n), P << t*np.eye(n)]
    cons += [A.T@P + P@A + 2*alpha*P << -1e-6*np.eye(n) for A in As]
    pr = cp.Problem(cp.Minimize(t), cons)
    try: pr.solve(solver='CLARABEL')
    except Exception: return False, None, np.inf
    if P.value is None: return False, None, np.inf
    Ps = 0.5*(P.value + P.value.T)
    Po = Ti.T @ Ps @ Ti   # back to original coordinates
    marg = max(np.max(np.linalg.eigvalsh(g['A'].T@Po + Po@g['A'] + 2*alpha*Po)) / np.max(np.linalg.eigvalsh(Po)) for g in gl)
    ok = (np.min(np.linalg.eigvalsh(Po)) > 0) and marg <= 1e-9
    return ok, Po, marg

def scan(box, alpha=0.01):
    Gb = LS.grid_lat(P0, K0, ls, box, vxg, scg, rtg, mg)
    grp = defaultdict(list)
    for g in Gb: grp[g['info'][:4]].append(g)
    fails = []; Ps = {}
    for k, gl in grp.items():
        ok, P, m = certify(gl, alpha, 6)
        if not ok: fails.append((k, m))
        else: Ps[k] = P
    return fails, Ps, grp

def max_alpha_theta(gl, n, lo=0.0, hi=3.0, tol=0.01):
    ok, P, _ = certify(gl, lo, n)
    if not ok: return 0.0, None
    Pb = P
    while hi - lo > tol:
        mid = 0.5*(lo + hi); ok, P, _ = certify(gl, mid, n)
        if ok: lo, Pb = mid, P
        else: hi = mid
    return lo, Pb

if __name__ == '__main__':
    for box in ([0.8, 1.2], [0.7, 1.3], [0.6, 1.4]):
        fails, Ps, grp = scan(box)
        print(box, 'certified', len(Ps), 'of', len(grp), 'points; failures', len(fails))
