"""Scenario definitions, Monte Carlo and sensitivity campaigns (picklable)."""
import math, copy, numpy as np
from avsim import Path, seg_kappa, simulate, metrics, P0

CTRLS = ['PID', 'FPID', 'NNFPIDg', 'NNFPID', 'SMC', 'MPC']

def ramp_gust(t, t0, t1, F, tr=1.0):
    if t < t0 or t > t1: return 0.0
    if t < t0 + tr: return F * 0.5 * (1 - math.cos(math.pi * (t - t0) / tr))
    if t > t1 - tr: return F * 0.5 * (1 - math.cos(math.pi * (t1 - t) / tr))
    return F

def path_S1():
    return Path(*seg_kappa([(60, 0), (60 * math.pi / 2, 1 / 60), (40, 0), (40 * math.pi / 3, -1 / 40), (100, 0)]))
def path_S2():
    return Path(*seg_kappa([(30, 0), (80 * math.pi / 3, 1 / 80), (300, 0)]))
def path_S3():
    return Path(*seg_kappa([(110, 0), (100 * math.pi / 2, 1 / 100), (300, 0)]))
def path_S4():
    R = 40.0
    return Path(*seg_kappa([(30, 0), (R * math.pi / 2, 1 / R), (R * math.pi / 2, -1 / R),
                            (R * math.pi / 2, 1 / R), (R * math.pi / 2, -1 / R), (60, 0)]))
def path_S5a():   # hairpin
    return Path(*seg_kappa([(30, 0), (15 * math.pi, 1 / 15), (60, 0)]), smooth=4.0)
def path_S5b():   # slalom / rapid steering transitions
    kf = lambda s: (1 / 25.0) * math.sin(2 * math.pi * (s - 30) / 50.0) if 30 <= s <= 230 else 0.0
    return Path(kf, 290.0, smooth=2.0)
def path_S6():
    return Path(*seg_kappa([(60, 0), (50 * math.pi / 2, 1 / 50), (80, 0)]))

def scenario(name, ctrl, gains, seed=1, aw=True, nn_kw=None, mu=None, record=True, time_ctrl=False):
    p = dict(P0)
    if name == 'S1':
        pa = path_S1(); v = 15.0
        return simulate(ctrl, pa, lambda t: v, T=pa.s[-1] / v, gains=gains, seed=seed, aw=aw, nn_kw=nn_kw,
                        record=record, time_ctrl=time_ctrl)
    if name == 'S2':
        pa = path_S2(); pt = dict(p, mu=0.7)
        vr = lambda t: 6.0 if t < 5 else (10.0 if t < 20 else 7.0)
        mf = lambda t: 1200.0 if t < 12 else 1500.0
        return simulate(ctrl, pa, vr, T=35.0, p_true=pt, gains=gains, seed=seed, aw=aw, nn_kw=nn_kw,
                        mass_fn=mf, record=record)
    if name == 'S3':
        pa = path_S3(); v = 15.0
        df = lambda t: {'Fw': ramp_gust(t, 6, 10, 2000.0), 'slope': math.atan(0.06) if 14 <= t <= 24 else 0.0}
        return simulate(ctrl, pa, lambda t: v, T=30.0, gains=gains, seed=seed, aw=aw, nn_kw=nn_kw,
                        dist_fn=df, record=record)
    if name == 'S4':
        pa = path_S4(); v = 12.0; pt = dict(p, mu=mu if mu else 0.9)
        return simulate(ctrl, pa, lambda t: v, T=pa.s[-1] / v, p_true=pt, gains=gains, seed=seed, aw=aw,
                        nn_kw=nn_kw, record=record)
    if name == 'S5a':
        pa = path_S5a(); v = 7.0
        return simulate(ctrl, pa, lambda t: v, T=pa.s[-1] / v, gains=gains, seed=seed, aw=aw, nn_kw=nn_kw, record=record)
    if name == 'S5b':
        pa = path_S5b(); v = 12.0
        return simulate(ctrl, pa, lambda t: v, T=pa.s[-1] / v, gains=gains, seed=seed, aw=aw, nn_kw=nn_kw, record=record)
    if name == 'S6':
        pa = path_S6(); v = 10.0
        pn = dict(p, delta_max=math.radians(10.0), delta_rate=math.radians(20.0))
        return simulate(ctrl, pa, lambda t: v, T=pa.s[-1] / v, p_nom=pn, gains=gains, seed=seed, aw=aw,
                        nn_kw=nn_kw, x0_off=(1.5, 0.0), record=record)
    raise ValueError(name)

# ---------------------------------------------------------------- Monte Carlo
def mc_case(i, base_seed=2026):
    rng = np.random.default_rng(base_seed + i)
    mu = rng.uniform(0.4, 1.0); mf = rng.uniform(0.8, 1.3); cf = rng.uniform(0.7, 1.1)
    Rmin = 40.0
    vmax = math.sqrt(0.7 * mu * 9.81 * Rmin)
    v = min(rng.uniform(8.0, 18.0), vmax)
    Fw = rng.uniform(0.0, 2000.0); tw = rng.uniform(4.0, 14.0)
    return dict(i=i, mu=mu, mf=mf, cf=cf, v=v, Fw=Fw, tw=tw, seed=base_seed + i)

def run_mc(args):
    ctrl, case, gains, nn_kw = args
    pa = path_S4()
    pt = dict(P0, mu=case['mu'], m=P0['m'] * case['mf'], Iz=P0['Iz'] * case['mf'],
              Cf=P0['Cf'] * case['cf'], Cr=P0['Cr'] * case['cf'])
    df = lambda t: {'Fw': ramp_gust(t, case['tw'], case['tw'] + 4.0, case['Fw'])}
    o = simulate(ctrl, pa, lambda t: case['v'], T=pa.s[-1] / case['v'], p_true=pt, gains=gains,
                 seed=case['seed'], dist_fn=df, nn_kw=nn_kw, record=True)
    m = metrics(o, t_from=1.0); m.update(ctrl=ctrl, **{k: case[k] for k in ('i', 'mu', 'mf', 'cf', 'v', 'Fw')})
    m['progress'] = o['progress']
    return m

# ---------------------------------------------------------- sensitivity sweeps
SWEEPS = dict(mu=[0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
              mass=[0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4],
              speed=[6.0, 8.0, 10.0, 12.0, 14.0, 16.0],
              wind=[0.0, 500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0],
              noise=[0.0, 1.0, 2.0, 4.0])

def run_sweep(args):
    ctrl, var, val, seed, gains, nn_kw = args
    pa = path_S4()
    mu, mf, v, Fw, nz = 0.7, 1.0, 11.0, 0.0, 1.0
    if var == 'mu': mu = val
    if var == 'mass': mf = val
    if var == 'speed': v = val; mu = 0.9
    if var == 'wind': Fw = val
    if var == 'noise': nz = val
    pt = dict(P0, mu=mu, m=P0['m'] * mf, Iz=P0['Iz'] * mf)
    df = lambda t: {'Fw': ramp_gust(t, 5.0, 12.0, Fw)}
    o = simulate(ctrl, pa, lambda t: v, T=pa.s[-1] / v, p_true=pt, gains=gains, seed=seed,
                 dist_fn=df, noise=nz, nn_kw=nn_kw)
    m = metrics(o, t_from=1.0); m.update(ctrl=ctrl, var=var, val=val, seed=seed, progress=o['progress'])
    return m
