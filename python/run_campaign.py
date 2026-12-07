"""Run all deterministic scenarios, Monte Carlo and sweeps with the certified gain set.
Usage: python run_campaign.py <part>   part in {scen, mc, sweep, aw, timing}
Outputs under ../results/ (raw .npz logs + CSV summaries)."""
import os as _os
_BASE = _os.path.dirname(_os.path.abspath(__file__))
_ROOT = _os.path.dirname(_BASE)

import sys, os, json, time, math, copy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
import experiments as X
from avsim import metrics

OUT = _os.path.join(_ROOT, 'results'); os.makedirs(OUT, exist_ok=True)
G = json.load(open(_os.path.join(_BASE, 'gains_certified.json')))
for k in ('lat', 'lon', 'Kbox', 'Kbox_lat', 'Kbox_lon'):
    if k not in G: continue
    G[k] = tuple(G[k])
if 'mpc' in G: G['mpc']['q'] = tuple(G['mpc']['q'])
NN = dict(eta=G.get('nn_eta', 0.01), n_out=int(G.get('nn_nout', 5)), eta_ff=G.get('nn_eta_ff', 0.05))

SCEN = ['S1', 'S2', 'S3', 'S4a', 'S4b', 'S5a', 'S5b']

def _scen(args):
    name, ctrl, seed = args
    if name == 'S4a': o = X.scenario('S4', ctrl, G, seed=seed, nn_kw=NN, mu=0.9)
    elif name == 'S4b': o = X.scenario('S4', ctrl, G, seed=seed, nn_kw=NN, mu=0.4)
    else: o = X.scenario(name, ctrl, G, seed=seed, nn_kw=NN)
    np.savez_compressed(f'{OUT}/log_{name}_{ctrl}_s{seed}.npz', **{k: v for k, v in o.items() if isinstance(v, np.ndarray)})
    m = metrics(o, t_from=1.0); m.update(scenario=name, ctrl=ctrl, seed=seed, progress=o['progress'])
    # settling/recovery metrics for S2 (speed) and S3 (gust)
    t = o['t']
    if name == 'S2':
        ev = o['vref'] - o['v']
        for tag, t0, v1 in (('step1', 5.0, 10.0), ('load', 12.0, 10.0), ('step2', 20.0, 7.0)):
            sel = (t >= t0) & (t < t0 + 7.0)
            e = ev[sel]; tt = t[sel]
            band = 0.02 * max(abs(v1), 1.0)
            out = np.where(np.abs(e) > band)[0]
            m[f'{tag}_settle_s'] = float(tt[out[-1]] - t0) if len(out) else 0.0
            if tag != 'load':
                v0 = 6.0 if tag == 'step1' else 10.0
                m[f'{tag}_overshoot_pct'] = float(max(0.0, np.max(np.sign(v1 - v0) * (o['v'][sel] - v1))) / abs(v1 - v0) * 100)
            else:
                m['load_max_dev'] = float(np.max(np.abs(e)))
    if name == 'S3':
        sel = (t >= 6.0) & (t < 14.0); ey = o['ey'][sel]; tt = t[sel]
        m['gust_max_dev'] = float(np.max(np.abs(ey)))
        out = np.where(np.abs(ey) > 0.05)[0]
        m['gust_recovery_s'] = float(tt[out[-1]] - 10.0) if len(out) and tt[out[-1]] > 10.0 else 0.0
        sel2 = (t >= 14.0) & (t < 26.0)
        m['slope_v_dev'] = float(np.max(np.abs((o['vref'] - o['v'])[sel2])))
    return m

def run_scen(seeds=(1, 2, 3, 4, 5)):
    jobs = [(s, c, sd) for s in SCEN for c in X.CTRLS for sd in seeds]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_scen, jobs))
    df = pd.DataFrame(rows); df.to_csv(f'{OUT}/scenarios_raw.csv', index=False); return df

def run_mc(n=60):
    cases = [X.mc_case(i) for i in range(n)]
    jobs = [(c, case, G, NN) for case in cases for c in X.CTRLS]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(X.run_mc, jobs))
    df = pd.DataFrame(rows); df.to_csv(f'{OUT}/montecarlo_raw.csv', index=False); return df

def run_sweep(seeds=(11, 12, 13)):
    jobs = [(c, var, val, sd, G, NN) for var, vals in X.SWEEPS.items() for val in vals
            for c in X.CTRLS for sd in seeds]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(X.run_sweep, jobs))
    df = pd.DataFrame(rows); df.to_csv(f'{OUT}/sweeps_raw.csv', index=False); return df

def _aw(args):
    ctrl, aw, seed = args
    o = X.scenario('S6', ctrl, G, seed=seed, aw=aw, nn_kw=NN)
    np.savez_compressed(f'{OUT}/log_S6_{ctrl}_aw{int(aw)}_s{seed}.npz', **{k: v for k, v in o.items() if isinstance(v, np.ndarray)})
    t = o['t']; ey = o['ey']
    out = np.where(np.abs(ey) > 0.1)[0]
    sat = float(np.mean(np.abs(o['dcmd']) >= math.radians(10.0) - 1e-6))
    m = metrics(o, t_from=0.0)
    m.update(ctrl=ctrl, aw=aw, seed=seed, settle_01m_s=float(t[out[-1]]) if len(out) else 0.0,
             overshoot_m=float(max(0.0, -np.min(ey[t > 0.5]))), sat_frac=sat, progress=o['progress'])
    return m

def run_aw(seeds=(1, 2, 3)):
    jobs = [(c, aw, sd) for c in ['PID', 'FPID', 'NNFPIDg', 'NNFPID'] for aw in (True, False) for sd in seeds] + \
           [(c, True, sd) for c in ['SMC', 'MPC'] for sd in seeds]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_aw, jobs))
    df = pd.DataFrame(rows); df.to_csv(f'{OUT}/antiwindup_raw.csv', index=False); return df

def run_timing():
    """Per-call execution time of each controller's step (Python 3, single thread),
    measured inside the closed loop of S1 with time.perf_counter_ns (n=5 runs)."""
    import platform, subprocess
    rows = []
    for c in X.CTRLS:
        for sd in (1, 2, 3, 4, 5):
            o = X.scenario('S1', c, G, seed=sd, nn_kw=NN, record=False, time_ctrl=True)
            tc = o['tc_ns'] / 1e3   # microseconds
            rows.append(dict(ctrl=c, seed=sd, n=len(tc), mean_us=tc.mean(), median_us=np.median(tc),
                             p99_us=np.percentile(tc, 99), p999_us=np.percentile(tc, 99.9), max_us=tc.max()))
    df = pd.DataFrame(rows); df.to_csv(f'{OUT}/timing_python.csv', index=False)
    try:
        cpu = subprocess.run(['lscpu'], capture_output=True, text=True).stdout
    except Exception:
        cpu = platform.processor()
    open(f'{OUT}/cpu_info.txt', 'w').write(platform.platform() + '\n' + platform.python_version() + '\n' + cpu)
    return df

if __name__ == '__main__':
    part = sys.argv[1]
    t0 = time.time()
    df = {'scen': run_scen, 'mc': run_mc, 'sweep': run_sweep, 'aw': run_aw, 'timing': run_timing}[part]()
    print(part, 'rows', len(df), 'wall_s', round(time.time() - t0, 1))

