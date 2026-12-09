# Classify each Monte Carlo case against the stability envelope (Assumption 1) and
# the sampled-data certificate grid (certificate_discrete.csv). Steady-state estimate:
# cornering at R_min = 40 m, effective secant stiffness from the Pacejka curve of avsim.P0.
import math, numpy as np, pandas as pd
from scipy.optimize import brentq
import experiments as X
from avsim import P0
Cp, Ep = P0['Cp'], P0['Ep']
def fnorm(x): return math.sin(Cp*math.atan(x - Ep*(x - math.atan(x))))
def secant_ratio(u):            # normalised force F/D = u  ->  secant/linear stiffness ratio
    if u <= 1e-9: return 1.0
    x = brentq(lambda x: fnorm(x) - u, 1e-9, 2.13)   # force peak of the normalised curve is at x = 2.134
    return fnorm(x)/(Cp*x)
import os
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT = os.path.join(_ROOT, 'results')
cert = pd.read_csv(os.path.join(OUT, 'certificate_discrete.csv'))
V = sorted(cert.vx.unique()); S = sorted(cert.sc.unique()); M = sorted(cert.m.unique())
bad = cert[(~cert.feasible) & (cert.rt == 1.0)][['vx','sc','m']].values.tolist()
def bracket(g, x):
    g = list(g)
    if x <= g[0]: return [g[0]]
    if x >= g[-1]: return [g[-1]]
    for a, b in zip(g[:-1], g[1:]):
        if a <= x <= b: return [a, b]
rows = []
for i in range(60):
    c = X.mc_case(i); R = 40.0
    u = c['v']**2/R/(c['mu']*9.81)
    s_c = c['cf']*secant_ratio(u)
    m = 1200.0*c['mf']
    outside = []
    if s_c < 0.5: outside.append('stiffness<0.5')
    if s_c > 1.0: outside.append('stiffness>1')
    if m > 1500: outside.append('mass>1500')
    corners = [(v, s, mm) for v in bracket(V, c['v']) for s in bracket(S, s_c) for mm in bracket(M, m)]
    near = any([v, s, mm] in bad for v, s, mm in corners)
    rows.append(dict(i=i, mu=c['mu'], v=c['v'], cf=c['cf'], mf=c['mf'], util=u, s_c=s_c, m=m,
                     outside=';'.join(outside), near_uncert=near))
E = pd.DataFrame(rows)
mc = pd.read_csv(os.path.join(OUT, 'montecarlo_raw.csv'))
mc['fail'] = (mc.progress < 0.95) | mc.diverged | (mc.lat_max > 1.0)   # same definition as Table tab:mc
fail = mc[mc.fail].groupby('ctrl').i.apply(lambda s: sorted(s.tolist())).to_dict()
E.to_csv(os.path.join(OUT, 'mc_envelope.csv'), index=False)
print('util range', E.util.min().round(3), E.util.max().round(3), ' s_c range', E.s_c.min().round(3), E.s_c.max().round(3))
print('outside envelope:', (E.outside != '').sum(), E[E.outside != ''][['i','s_c','m','outside']].to_string())
print('in cell touching an uncertified grid point:', E.near_uncert.sum(), E[E.near_uncert].i.tolist())
for k, v in fail.items(): print(k, v, ' outside:', [j for j in v if E.loc[j,'outside']], ' near:', [j for j in v if E.loc[j,'near_uncert']])
