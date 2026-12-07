"""
avsim.py -- reproducible benchmark for EGYR-D-26-00675 (revision).
Ackermann vehicle: 3-DOF planar dynamic bicycle model, Pacejka lateral tyres
(mu-scaled), first-order steering actuator with angle/rate limits, first-order
traction-force lag, aero/rolling/slope resistance, crosswind force + yaw moment,
Gaussian sensor noise.  Controllers: PID, Fuzzy-PID, NN-Fuzzy-PID (proposed),
SMC, LTV-MPC (OSQP).  All units SI.
"""
import math, time
import numpy as np

# ----------------------------------------------------------------------------
# Vehicle parameters (nominal; Table 1 of the revised manuscript)
# ----------------------------------------------------------------------------
P0 = dict(m=1200.0, L=2.6, lf=1.1, lr=1.5, Iz=1800.0, track=1.5,
          Cf=55000.0, Cr=60000.0,           # axle cornering stiffness [N/rad]
          Cp=1.3, Ep=-0.5,                  # Pacejka shape/curvature factors
          mu=0.9, g=9.81,
          delta_max=math.radians(30.0), delta_rate=math.radians(35.0),
          tau_s=0.08,                       # steering actuator time constant [s]
          tau_x=0.15,                       # traction force time constant [s]
          f_roll=0.012, rho_air=1.2, CdA=0.66,
          a_min=-4.0, a_max=2.5,            # longitudinal accel command limits
          x_wind=0.3)                       # centre of pressure ahead of CG [m]

def pacejka(alpha, C_alpha, Fz, mu, Cp, Ep):
    D = mu * Fz
    B = C_alpha / (Cp * D)
    Ba = B * alpha
    return D * math.sin(Cp * math.atan(Ba - Ep * (Ba - math.atan(Ba))))

# ----------------------------------------------------------------------------
# Path utilities
# ----------------------------------------------------------------------------
class Path:
    def __init__(self, kappa_fn, length, ds=0.1, smooth=8.0):
        s = np.arange(0.0, length + ds, ds)
        k = np.array([kappa_fn(si) for si in s])
        if smooth > 0:                      # moving average -> continuous curvature
            w = max(1, int(smooth / ds))
            k = np.convolve(k, np.ones(w) / w, mode='same')
        psi = np.concatenate([[0.0], np.cumsum(0.5 * (k[1:] + k[:-1]) * ds)])
        x = np.concatenate([[0.0], np.cumsum(np.cos(0.5 * (psi[1:] + psi[:-1])) * ds)])
        y = np.concatenate([[0.0], np.cumsum(np.sin(0.5 * (psi[1:] + psi[:-1])) * ds)])
        self.s, self.k, self.psi, self.x, self.y, self.ds = s, k, psi, x, y, ds
        self.n = len(s)

    def project(self, X, Y, i0):
        lo, hi = max(0, i0 - 30), min(self.n, i0 + 400)
        dx = self.x[lo:hi] - X; dy = self.y[lo:hi] - Y
        j = lo + int(np.argmin(dx * dx + dy * dy))
        return j

    def errors(self, X, Y, psi, j):
        ps = self.psi[j]
        ey = -(X - self.x[j]) * math.sin(ps) + (Y - self.y[j]) * math.cos(ps)
        epsi = (psi - ps + math.pi) % (2 * math.pi) - math.pi
        return ey, epsi, self.k[j], self.s[j]

    def kappa_at(self, s):
        j = min(self.n - 1, max(0, int(round(s / self.ds))))
        return self.k[j]

    def dkappa_at(self, s):
        j = min(self.n - 2, max(1, int(round(s / self.ds))))
        return (self.k[j + 1] - self.k[j - 1]) / (2 * self.ds)

def seg_kappa(segments):
    """segments: list of (length, curvature)."""
    edges = np.cumsum([0.0] + [L for L, _ in segments])
    ks = [k for _, k in segments]
    def f(s):
        for i in range(len(ks)):
            if s < edges[i + 1]:
                return ks[i]
        return ks[-1]
    return f, edges[-1]

# ----------------------------------------------------------------------------
# Plant
# ----------------------------------------------------------------------------
def plant_deriv(x, u, p, dist):
    X, Y, psi, vx, vy, r, d, Fx = x
    dcmd, Fxcmd = u
    m, Iz, lf, lr = p['m'], p['Iz'], p['lf'], p['lr']
    vxs = max(vx, 1.0)
    af = d - math.atan2(vy + lf * r, vxs)
    ar = -math.atan2(vy - lr * r, vxs)
    Fzf = m * p['g'] * lr / (lf + lr); Fzr = m * p['g'] * lf / (lf + lr)
    Fyf = pacejka(af, p['Cf'], Fzf, p['mu'], p['Cp'], p['Ep'])
    Fyr = pacejka(ar, p['Cr'], Fzr, p['mu'], p['Cp'], p['Ep'])
    Fw = dist.get('Fw', 0.0); slope = dist.get('slope', 0.0)
    Fres = p['f_roll'] * m * p['g'] * (1 if vx > 0.1 else 0) + 0.5 * p['rho_air'] * p['CdA'] * vx * vx \
        + m * p['g'] * math.sin(slope)
    dvx = (Fx - Fyf * math.sin(d) - Fres) / m + vy * r
    dvy = (Fyf * math.cos(d) + Fyr + Fw) / m - vx * r
    dr = (lf * Fyf * math.cos(d) - lr * Fyr + p['x_wind'] * Fw) / Iz
    dd = (min(max(dcmd, -p['delta_max']), p['delta_max']) - d) / p['tau_s']
    dd = min(max(dd, -p['delta_rate']), p['delta_rate'])
    Fxlim = 0.9 * p['mu'] * m * p['g']
    dFx = (min(max(Fxcmd, -Fxlim), Fxlim) - Fx) / p['tau_x']
    return np.array([vx * math.cos(psi) - vy * math.sin(psi),
                     vx * math.sin(psi) + vy * math.cos(psi),
                     r, dvx, dvy, dr, dd, dFx]), (af, ar, Fyf, Fyr)

def rk4(x, u, p, dist, h):
    k1, _ = plant_deriv(x, u, p, dist)
    k2, _ = plant_deriv(x + 0.5 * h * k1, u, p, dist)
    k3, _ = plant_deriv(x + 0.5 * h * k2, u, p, dist)
    k4, aux = plant_deriv(x + h * k3, u, p, dist)
    return x + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4), aux

# ----------------------------------------------------------------------------
# Fuzzy gain-scheduling layer (7 triangular MFs, zero-order Sugeno, product AND)
# ----------------------------------------------------------------------------
LV = {'NB': -1.0, 'NM': -2/3, 'NS': -1/3, 'ZO': 0.0, 'PS': 1/3, 'PM': 2/3, 'PB': 1.0}
_KP = """PB PB PM PM PS ZO ZO
PB PB PM PS PS ZO NS
PM PM PM PS ZO NS NS
PM PM PS ZO NS NM NM
PS PS ZO NS NS NM NM
PS ZO NS NM NM NM NB
ZO ZO NM NM NM NB NB"""
_KI = """NB NB NM NM NS ZO ZO
NB NB NM NS NS ZO ZO
NB NM NS NS ZO PS PS
NM NM NS ZO PS PM PM
NM NS ZO PS PS PM PB
ZO ZO PS PS PM PB PB
ZO ZO PS PM PM PB PB"""
_KD = """PS NS NB NB NB NM PS
PS NS NB NM NM NS ZO
ZO NS NM NM NS NS ZO
ZO NS NS NS NS NS ZO
ZO ZO ZO ZO ZO ZO ZO
PB NS PS PS PS PS PB
PB PM PM PM PS PS PB"""
def _tab(t):
    return np.array([[LV[w] for w in row.split()] for row in t.strip().split('\n')])
RULES = np.stack([_tab(_KP), _tab(_KI), _tab(_KD)])   # (3,7,7) rows: e, cols: de
RULE_TEXT = dict(Kp=_KP, Ki=_KI, Kd=_KD)
CENTERS = np.linspace(-1, 1, 7)

def mf7(z):
    z = min(max(z, -1.0), 1.0)
    mu = np.maximum(0.0, 1.0 - np.abs(z - CENTERS) * 3.0)   # half-width 1/3
    return mu

def fuzzy_out(E, EC):
    me, mc = mf7(E), mf7(EC)
    w = np.outer(me, mc)
    return np.tensordot(RULES, w, axes=([1, 2], [0, 1])) / w.sum()

# ----------------------------------------------------------------------------
# Controllers
# ----------------------------------------------------------------------------
class PIDCore:
    """PID on error e with filtered derivative, back-calculation anti-windup,
    gain-scheduling hook.  Output u is a 'correction' (sign handled outside)."""
    def __init__(self, K0, Ts, umin, umax, Tf=0.05, Tt=0.5, aw=True,
                 mode='pid', Ge=1.0, Gde=1.0, GI=1.0, rho=(0.5, 0.5, 0.5),
                 nn=None, Kbox=(0.4, 2.0), Tsch=0.0):
        self.K0 = np.array(K0, float); self.Ts = Ts
        self.umin, self.umax, self.Tf, self.Tt, self.aw = umin, umax, Tf, Tt, aw
        self.mode, self.Ge, self.Gde, self.GI = mode, Ge, Gde, GI
        self.rho = np.array(rho); self.nn = nn; self.Kbox = Kbox
        self.I = 0.0; self.e_prev = None; self.de = 0.0
        self.K = self.K0.copy(); self.Tsch = Tsch; self.sc_f = np.ones(3)

    def step(self, e, ff, sched, ff_fn=None, s_plant=1.0, s_u=1.0):
        """ff: fixed feed-forward value, or None when ff_fn(theta_ff) -> (ff, dff/dtheta[2]).
        s_u = d(out)/d(u) (-1 steering, +1 speed); s_plant = sign of d(e)/d(out)."""
        Ts = self.Ts
        if self.e_prev is None: self.e_prev = e
        a = Ts / (self.Tf + Ts)
        self.de = (1 - a) * self.de + a * (e - self.e_prev) / Ts
        self.e_prev = e
        E, EC = e / self.Ge, self.de / self.Gde
        scale = np.ones(3); th_ff = np.zeros(2)
        if self.mode in ('fpid', 'nnfpid'):
            scale = scale + self.rho * fuzzy_out(E, EC)
        if self.mode == 'nnfpid':
            xi = np.array([max(-1, min(1, E)), max(-1, min(1, EC)),
                           max(-1, min(1, self.I / self.GI)), sched[0], sched[1]])
            th = self.nn.forward(xi)
            scale = scale + th[:3]
            if len(th) > 3 and self.nn.adapt_ff: th_ff = th[3:5] / self.nn.rhoN
        dff = np.zeros(2)
        if ff_fn is not None:
            ff, dff = ff_fn(th_ff)
        if self.Tsch > 0:                              # low-pass filter on the schedule (anti-chatter)
            b = Ts / (self.Tsch + Ts); self.sc_f = (1 - b) * self.sc_f + b * scale; scale = self.sc_f
        lo, hi = self.Kbox
        K = self.K0 * np.clip(scale, lo, hi)          # projection onto gain box
        self.K = K; self.th_ff = th_ff
        u_un = K[0] * e + K[1] * self.I + K[2] * self.de
        out_un = ff + s_u * u_un
        out = min(max(out_un, self.umin), self.umax)
        if self.aw:
            self.I += Ts * (e + s_u * (out - out_un) / (max(K[1], 1e-6) * self.Tt))
        else:
            self.I += Ts * e
        if self.mode == 'nnfpid':
            x = np.array([e, self.I, self.de]) / np.array([self.Ge, self.GI, self.Gde])
            self.nn.update(e / self.Ge, x, s_plant * s_u, s_plant * dff)
        return out

class NNTuner:
    """5-10-3 tanh MLP producing bounded multiplicative gain corrections theta.
    Online update: normalised gradient of J=1/2 e^2 (plant-sign assumption
    de/du<0 i.e. du/dK_j = x_j), sigma-modification, dead-zone, weight
    projection.  theta = rho_N * tanh(W2 h + b2)."""
    def __init__(self, seed=0, nh=10, eta=0.03, sigma=0.02, rhoN=0.5,
                 dz=0.02, Wmax=5.0, n_out=3, eta_ff=None):
        rng = np.random.default_rng(seed)
        self.W1 = rng.normal(0, 0.3, (nh, 5)); self.b1 = np.zeros(nh)
        self.W2 = np.zeros((n_out, nh)); self.b2 = np.zeros(n_out)
        self.adapt_ff = n_out >= 5; self.eta_ff = eta if eta_ff is None else eta_ff
        self.W1_0 = self.W1.copy()
        self.eta, self.sigma, self.rhoN, self.dz, self.Wmax = eta, sigma, rhoN, dz, Wmax
        self.xi = np.zeros(5)

    def forward(self, xi):
        self.xi = xi
        self.h = np.tanh(self.W1 @ xi + self.b1)
        self.o = np.tanh(self.W2 @ self.h + self.b2)
        return self.rhoN * self.o

    def update(self, en, x, sgn_gain=-1.0, dff=None):
        """dJ/dtheta: gains j<3: en*sgn_gain*x_j (sgn_gain = s_plant*s_u);
        feed-forward j=3,4: en*s_plant*dff_j (dff already normalised)."""
        n = self.W2.shape[0]
        g_theta = np.zeros(n)
        if abs(en) >= self.dz:                      # dead-zone: no learning on noise
            g_theta[:3] = en * sgn_gain * x
            if self.adapt_ff and dff is not None:
                g_theta[3:5] = en * dff * (self.eta_ff / self.eta)
        nrm = 1.0 + self.xi @ self.xi
        go = g_theta * self.rhoN * (1 - self.o ** 2)          # through output tanh
        gW2 = np.outer(go, self.h); gb2 = go
        gh = (self.W2.T @ go) * (1 - self.h ** 2)
        gW1 = np.outer(gh, self.xi); gb1 = gh
        eta = self.eta / nrm
        self.W2 -= eta * gW2 + self.eta * self.sigma * self.W2
        self.b2 -= eta * gb2 + self.eta * self.sigma * self.b2
        self.W1 -= eta * gW1 + self.eta * self.sigma * (self.W1 - self.W1_0)
        self.b1 -= eta * gb1 + self.eta * self.sigma * self.b1
        for W in (self.W1, self.W2):                # norm projection
            n = np.linalg.norm(W)
            if n > self.Wmax: W *= self.Wmax / n

    def n_params(self):
        return self.W1.size + self.b1.size + self.W2.size + self.b2.size


class SMCLat:
    def __init__(self, lam=0.8, eta=0.6, phi=0.4, k=1.2, L=2.6, dmax=0.52):
        self.lam, self.eta, self.phi, self.k, self.L, self.dmax = lam, eta, phi, k, L, dmax
    def step(self, ey, epsi, kap, v):
        v = max(v, 1.0)
        s = v * math.sin(epsi) + self.lam * ey
        sat = max(-1, min(1, s / self.phi))
        r_des = v * kap - (self.lam * v * math.sin(epsi) + self.eta * sat + self.k * s) / (v * max(math.cos(epsi), 0.2))
        d = math.atan(self.L * r_des / v)
        return max(-self.dmax, min(self.dmax, d))

class SMCLon:
    def __init__(self, lam=0.5, eta=0.5, phi=0.5, k=1.0, amin=-4, amax=2.5, Ts=0.01):
        self.lam, self.eta, self.phi, self.k = lam, eta, phi, k
        self.amin, self.amax, self.Ts, self.I = amin, amax, Ts, 0.0
    def step(self, ev, aff):
        s = ev + self.lam * self.I
        a_un = aff + self.lam * ev + self.eta * max(-1, min(1, s / self.phi)) + self.k * s
        a = max(self.amin, min(self.amax, a_un))
        if a == a_un: self.I += self.Ts * ev        # conditional integration
        return a

class LTVMPC:
    """Lateral LTV-MPC on the linear error model (Rajamani) + actuator lag.
    x=[ey, dey, epsi, depsi, delta], u=delta_cmd. Prediction step Tp, horizon N.
    Uses nominal (linear-tyre) model; curvature preview as known disturbance."""
    def __init__(self, p, Tp=0.05, N=20, q=(10.0, 0.5, 5.0, 0.5, 0.0), r=1.0, rd=20.0):
        import osqp, scipy.sparse as sp
        self.osqp, self.sp = osqp, sp
        self.p, self.Tp, self.N = p, Tp, N
        self.Q = np.diag(q); self.R = r; self.Rd = rd
        self.nx, self.nu = 5, 1
        self.prob = None; self.u_prev = 0.0

    def model(self, vx):
        p = self.p; m, Iz, lf, lr, Cf, Cr = p['m'], p['Iz'], p['lf'], p['lr'], p['Cf'], p['Cr']
        vx = max(vx, 2.0)
        A = np.zeros((5, 5)); B = np.zeros(5); E = np.zeros(5)
        A[0, 1] = 1
        A[1, 1] = -(Cf + Cr) / (m * vx); A[1, 2] = (Cf + Cr) / m; A[1, 3] = (-Cf * lf + Cr * lr) / (m * vx)
        A[1, 4] = Cf / m
        A[2, 3] = 1
        A[3, 1] = -(Cf * lf - Cr * lr) / (Iz * vx); A[3, 2] = (Cf * lf - Cr * lr) / Iz
        A[3, 3] = -(Cf * lf ** 2 + Cr * lr ** 2) / (Iz * vx); A[3, 4] = Cf * lf / Iz
        A[4, 4] = -1 / p['tau_s']; B[4] = 1 / p['tau_s']
        E[1] = -(Cf * lf - Cr * lr) / (m * vx) - vx
        E[3] = -(Cf * lf ** 2 + Cr * lr ** 2) / (Iz * vx)
        # ZOH discretisation (matrix exponential of augmented system)
        from scipy.linalg import expm
        M = np.zeros((7, 7)); M[:5, :5] = A; M[:5, 5] = B; M[:5, 6] = E
        Md = expm(M * self.Tp)
        return Md[:5, :5], Md[:5, 5], Md[:5, 6]

    def solve(self, x0, vx, psidot_des_seq):
        sp = self.sp; N, nx = self.N, self.nx
        Ad, Bd, Ed = self.model(vx)
        nz = (N + 1) * nx + N
        # cost
        Pq = sp.block_diag([sp.kron(sp.eye(N + 1), sp.csc_matrix(self.Q))] +
                           [self._rd_matrix(N)], format='csc')
        qv = np.zeros(nz); qv[(N + 1) * nx] = -self.Rd * self.u_prev   # first input rate vs previous
        # dynamics: x_{k+1} = Ad x_k + Bd u_k + Ed w_k
        Ax = sp.kron(sp.eye(N + 1), -sp.eye(nx)) + sp.kron(sp.eye(N + 1, k=-1), sp.csc_matrix(Ad))
        Bu = sp.kron(sp.vstack([sp.csc_matrix((1, N)), sp.eye(N)]), sp.csc_matrix(Bd.reshape(-1, 1)))
        Aeq = sp.hstack([Ax, Bu])
        leq = np.concatenate([-x0] + [-Ed * w for w in psidot_des_seq[:N]]); ueq = leq
        dm, dr = self.p['delta_max'], self.p['delta_rate'] * self.Tp
        Ain = sp.hstack([sp.csc_matrix((N, (N + 1) * nx)), sp.eye(N)])
        lin = -dm * np.ones(N); uin = dm * np.ones(N)
        D = sp.eye(N) - sp.eye(N, k=-1)
        Ard = sp.hstack([sp.csc_matrix((N, (N + 1) * nx)), D])
        lrd = -dr * np.ones(N); urd = dr * np.ones(N); lrd[0] += self.u_prev; urd[0] += self.u_prev
        A = sp.vstack([Aeq, Ain, Ard], format='csc')
        l = np.concatenate([leq, lin, lrd]); u = np.concatenate([ueq, uin, urd])
        if self.prob is None:
            self.prob = self.osqp.OSQP()
            self.prob.setup(Pq, qv, A, l, u, verbose=False, warm_start=True,
                            eps_abs=1e-4, eps_rel=1e-4, max_iter=4000, polish=False)
        else:
            self.prob.update(q=qv, l=l, u=u, Ax=A.data)
        res = self.prob.solve()
        uopt = res.x[(N + 1) * nx] if res.x is not None and np.all(np.isfinite(res.x)) else self.u_prev
        self.u_prev = float(np.clip(uopt, -self.p['delta_max'], self.p['delta_max']))
        return self.u_prev

    def _rd_matrix(self, N):
        sp = self.sp
        D = sp.eye(N) - sp.eye(N, k=-1)
        return (self.R * sp.eye(N) + self.Rd * (D.T @ D)).tocsc()

# ----------------------------------------------------------------------------
# Closed-loop simulation
# ----------------------------------------------------------------------------
KUS0 = P0['m'] / P0['L'] * (P0['lr'] / P0['Cf'] - P0['lf'] / P0['Cr'])   # rad/(m/s^2)
FF_DEFAULT = dict(use_ff=True, kus0=KUS0, dkus=0.008, tp0=0.2, dtp=0.15, dm=0.4, dres=0.5,
                  nrm_lat=0.02, nrm_lon=0.5)
DEFAULT_GAINS = dict(lat=(0.08, 0.01, 0.02), lon=(1.2, 0.3, 0.05),
                     l_s=3.0, Ge_lat=0.5, Gde_lat=1.0, GI_lat=1.0,
                     Ge_lon=2.0, Gde_lon=2.0, GI_lon=4.0)

class RLSKus:
    """Recursive least-squares estimate of the effective understeer gradient from the
    steady-cornering relation  delta - L*r/v = K_us * (v*r)  (a_y = v*r), with
    low-pass filtered signals, exponential forgetting and an excitation threshold.
    The estimate is clipped to the same interval as the neural feed-forward,
    K_us0 +/- Delta_K, and returned as theta = (K_hat - K_us0)/Delta_K in [-1, 1]."""
    def __init__(self, lam=0.998, ay_min=1.0, tau=0.2, P0=1.6e-5, kus0=None, dkus=0.008, Ts=0.01):
        self.lam, self.ay_min, self.b = lam, ay_min, Ts / (tau + Ts)
        self.P, self.P0 = P0, P0
        self.kus0 = KUS0 if kus0 is None else kus0
        self.dkus = dkus; self.k = self.kus0; self.yf = 0.0; self.phif = 0.0
    def update(self, delta, r, v, L):
        v = max(v, 1.0)
        y = delta - L * r / v; phi = v * r
        self.yf += self.b * (y - self.yf); self.phif += self.b * (phi - self.phif)
        if abs(self.phif) >= self.ay_min:
            g = self.P * self.phif / (self.lam + self.phif * self.P * self.phif)
            self.k += g * (self.yf - self.phif * self.k)
            self.P = min((self.P - g * self.phif * self.P) / self.lam, 100 * self.P0)
            self.k = min(max(self.k, self.kus0 - self.dkus), self.kus0 + self.dkus)
        return (self.k - self.kus0) / self.dkus


def make_controller(name, p, Ts, gains, seed=0, aw=True, nn_kw=None):
    nn_kw = nn_kw or {}
    if name in ('PID', 'FPID', 'NNFPID', 'NNFPIDg', 'NNPID', 'PIDRLS', 'NNPIDlat'):
        mode = {'PID': 'pid', 'FPID': 'fpid', 'NNFPID': 'nnfpid', 'NNFPIDg': 'nnfpid',
                'NNPID': 'nnfpid', 'PIDRLS': 'pid', 'NNPIDlat': 'nnfpid'}[name]
        if name == 'NNFPIDg':                    # ablation: gain adaptation only
            nn_kw = dict(nn_kw); nn_kw['n_out'] = 3; nn_kw.pop('eta_ff', None)
        nnl = NNTuner(seed=seed, **nn_kw) if mode == 'nnfpid' else None
        nnv = NNTuner(seed=seed + 1000, **nn_kw) if mode == 'nnfpid' else None
        kb = tuple(gains.get('Kbox_lat', gains.get('Kbox', (0.4, 2.0))))
        kbv = tuple(gains.get('Kbox_lon', gains.get('Kbox', (0.4, 2.0)))); rf = gains.get('rhoF', 0.5)
        if name == 'NNPID':                      # ablation: neural layer without the fuzzy schedule
            rf = 0.0
        rfl = 0.0 if name == 'NNPIDlat' else rf  # ablation: fuzzy schedule removed from the steering loop only
        lat = PIDCore(gains['lat'], Ts, -p['delta_max'], p['delta_max'], aw=aw, mode=mode,
                      Ge=gains['Ge_lat'], Gde=gains['Gde_lat'], GI=gains['GI_lat'], nn=nnl,
                      Kbox=kb, rho=(rfl, rfl, rfl), Tsch=gains.get('Tsch', 0.0))
        lon = PIDCore(gains['lon'], Ts, p['a_min'], p['a_max'], aw=aw, mode=mode,
                      Ge=gains['Ge_lon'], Gde=gains['Gde_lon'], GI=gains['GI_lon'], nn=nnv,
                      Kbox=kbv, rho=(rf, rf, rf), Tsch=gains.get('Tsch', 0.0))
        out = dict(kind='pid', lat=lat, lon=lon)
        if name == 'PIDRLS':                     # PID + understeer gradient estimated by RLS (no NN, no fuzzy)
            out['rls'] = RLSKus(**gains.get('rls', {}))
        return out
    if name == 'SMC':
        return dict(kind='smc', lat=SMCLat(L=p['L'], dmax=p['delta_max'], **gains.get('smc_lat', {})),
                    lon=SMCLon(Ts=Ts, amin=p['a_min'], amax=p['a_max'], **gains.get('smc_lon', {})))
    if name == 'MPC':
        mpc_kw = gains.get('mpc', {})
        lon = PIDCore(gains['lon'], Ts, p['a_min'], p['a_max'], aw=True, mode='pid',
                      Ge=gains['Ge_lon'], Gde=gains['Gde_lon'], GI=gains['GI_lon'])
        return dict(kind='mpc', lat=LTVMPC(p, **mpc_kw), lon=lon)
    raise ValueError(name)

def simulate(ctrl_name, path, vref_fn, T, p_true=None, p_nom=None, dist_fn=None,
             noise=1.0, seed=0, gains=None, Ts=0.01, h=0.002, x0_off=(0.0, 0.0),
             aw=True, nn_kw=None, mass_fn=None, record=True, time_ctrl=False):
    p_nom = dict(P0 if p_nom is None else p_nom)
    p_true = dict(p_nom if p_true is None else p_true)
    gains = gains or DEFAULT_GAINS
    rng = np.random.default_rng(seed)
    C = make_controller(ctrl_name, p_nom, Ts, gains, seed=seed, aw=aw, nn_kw=nn_kw)
    v0 = vref_fn(0.0)
    x = np.array([0.0, x0_off[0], x0_off[1], v0, 0.0, 0.0, 0.0,
                  p_true['f_roll'] * p_true['m'] * p_true['g'] + 0.5 * p_true['rho_air'] * p_true['CdA'] * v0 ** 2])
    j = 0; nsub = int(round(Ts / h)); steps = int(round(T / Ts))
    sig = np.array([0.02, 0.02, 0.003, 0.05, 0.05, 0.005]) * noise
    log = {k: [] for k in ('t', 'X', 'Y', 'ey', 'epsi', 'v', 'vref', 'delta', 'dcmd', 'a',
                           'Kp', 'Ki', 'Kd', 'Fx', 'af', 'ar', 'r', 'vy', 'Kpv', 'th_us', 'th_tp', 'th_m')}
    diverged = False
    tc = []; u = (0.0, 0.0); vref_prev = v0; aux = (0, 0, 0, 0)
    E_trac = 0.0; steer_eff = 0.0; d_prev = 0.0
    for k in range(steps):
        t = k * Ts
        if mass_fn is not None:
            p_true['m'] = mass_fn(t); p_true['Iz'] = P0['Iz'] * p_true['m'] / P0['m']
        meas = x[[0, 1, 2, 3, 4, 5]] + rng.normal(0, 1, 6) * sig
        Xm, Ym, psim, vm, vym, rm = meas
        j = path.project(Xm, Ym, j)
        ey, epsi, kap, s = path.errors(Xm, Ym, psim, j)
        vr = vref_fn(t); aff = (vr - vref_prev) / Ts if k > 0 else 0.0; vref_prev = vr
        aff = min(max(aff, p_nom['a_min']), p_nom['a_max'])   # reference feed-forward within actuator range
        ev = vr - vm
        t0 = time.perf_counter_ns() if time_ctrl else 0
        if C['kind'] in ('pid',):
            bss = 0.0
            if gains.get('beta_ff', False):           # steady-state sideslip compensation of the heading error
                bss = kap * (p_nom['lr'] - p_nom['lf'] * p_nom['m'] * vm * vm / (p_nom['L'] * p_nom['Cr']))
            ec = ey + gains['l_s'] * (epsi + bss)
            sched = (min(vm / 25.0, 1.0), max(-1, min(1, p_nom['L'] * kap / math.tan(p_nom['delta_max']))))
            ffp = gains.get('ff', FF_DEFAULT)
            def steer_ff(th, vm=vm, s=s):
                tp = max(0.0, ffp['tp0'] + ffp['dtp'] * th[1])
                kus = ffp['kus0'] + ffp['dkus'] * th[0]
                kp_ = path.kappa_at(s + vm * tp); v2 = vm * vm
                ff = math.atan(p_nom['L'] * kp_) + kus * v2 * kp_
                d0 = ffp['dkus'] * v2 * kp_
                d1 = (p_nom['L'] / (1 + (p_nom['L'] * kp_) ** 2) + kus * v2) * path.dkappa_at(s + vm * tp) * vm * ffp['dtp']
                return ff, np.array([d0, d1]) / ffp['nrm_lat']
            a_res = (p_nom['f_roll'] * p_nom['g'] + 0.5 * p_nom['rho_air'] * p_nom['CdA'] * vm * vm / p_nom['m'])
            def speed_ff(th, aff=aff, a_res=a_res):
                ff = (1 + ffp['dm'] * th[0]) * aff + (1 + ffp['dres'] * th[1]) * a_res
                return ff, np.array([ffp['dm'] * aff, ffp['dres'] * a_res]) / ffp['nrm_lon']
            if not ffp.get('use_ff', True):
                steer_ff = lambda th: (math.atan(p_nom['L'] * kap), np.zeros(2))
                speed_ff = lambda th: (aff, np.zeros(2))
            if 'rls' in C:                            # PID + RLS: estimated K_us replaces the learned one
                th_r = C['rls'].update(x[6], rm, vm, p_nom['L'])
                _sff = steer_ff
                steer_ff = lambda th, _sff=_sff, th_r=th_r: (_sff(np.array([th_r, 0.0]))[0], np.zeros(2))
            dcmd = C['lat'].step(ec, None, sched, ff_fn=steer_ff, s_plant=1.0, s_u=-1.0)
            a = C['lon'].step(ev, None, sched, ff_fn=speed_ff, s_plant=-1.0, s_u=1.0)
        elif C['kind'] == 'smc':
            dcmd = C['lat'].step(ey, epsi, kap, vm)
            a = C['lon'].step(ev, aff)
        else:
            mpc = C['lat']; N = mpc.N
            dey = vym + vm * math.sin(epsi)
            depsi = rm - vm * kap
            xs = np.array([ey, dey, epsi, depsi, x[6]])
            seq = [vm * path.kappa_at(s + vm * mpc.Tp * i) for i in range(N)]
            dcmd = mpc.solve(xs, vm, seq)
            a = C['lon'].step(ev, aff, (0, 0))
        if time_ctrl: tc.append(time.perf_counter_ns() - t0)
        u = (dcmd, p_nom['m'] * a)
        dist = dist_fn(t) if dist_fn else {}
        for _ in range(nsub):
            x, aux = rk4(x, u, p_true, dist, h)
        E_trac += max(x[7] * x[3], 0.0) * Ts
        steer_eff += ((x[6] - d_prev) / Ts) ** 2 * Ts; d_prev = x[6]
        if record:
            jt = path.project(x[0], x[1], j)
            eyt, epst, _, _ = path.errors(x[0], x[1], x[2], jt)
            for kk, vv in (('t', t), ('X', x[0]), ('Y', x[1]), ('ey', eyt), ('epsi', epst),
                           ('v', x[3]), ('vref', vr), ('delta', x[6]), ('dcmd', dcmd), ('a', a),
                           ('Fx', x[7]), ('af', aux[0]), ('ar', aux[1]), ('r', x[5]), ('vy', x[4])):
                log[kk].append(vv)
            if C['kind'] == 'pid':
                K = C['lat'].K; log['Kp'].append(K[0]); log['Ki'].append(K[1]); log['Kd'].append(K[2])
                log['Kpv'].append(C['lon'].K[0])
                log['th_us'].append((C['rls'].k - C['rls'].kus0) / C['rls'].dkus if 'rls' in C else C['lat'].th_ff[0])
                log['th_tp'].append(C['lat'].th_ff[1])
                log['th_m'].append(C['lon'].th_ff[0])
        if not np.all(np.isfinite(x)) or abs(x[5]) > 3.0:
            diverged = True
            break
        if path.s[j] > path.s[-1] - 5.0:
            break
    out = {k: np.array(v) for k, v in log.items()}
    out['E_trac_kJ'] = E_trac / 1e3; out['steer_eff'] = steer_eff
    out['tc_ns'] = np.array(tc); out['diverged'] = diverged
    out['progress'] = float(path.s[j] / path.s[-1])
    return out

def metrics(o, t_from=0.0, ev_window=None):
    t = o['t']; msk = t >= t_from
    ey = o['ey'][msk]; ev = (o['vref'] - o['v'])[msk]
    d = o['delta']
    return dict(lat_rmse=float(np.sqrt(np.mean(ey ** 2))), lat_max=float(np.max(np.abs(ey))),
                head_rmse_deg=float(np.degrees(np.sqrt(np.mean(o['epsi'][msk] ** 2)))),
                v_rmse=float(np.sqrt(np.mean(ev ** 2))),
                steer_rate_rms_dps=float(np.degrees(np.sqrt(np.mean((np.diff(d) / (t[1] - t[0])) ** 2)))),
                E_trac_kJ=float(o['E_trac_kJ']), steer_eff=float(o['steer_eff']),
                diverged=bool(o['diverged']))
