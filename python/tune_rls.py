"""Select the RLS baseline parameters on the tuning scenario (sinusoidal curvature,
peak 1/50 1/m, v = 12 and 18 m/s, mu = 0.9, sensor noise on), with the same
criterion as the other controllers: J = RMSE(e_y) + 0.01*RMS(steering rate, deg/s).
The tuning path is not used in any test.  (The original tuning path of the
campaign was not saved; this one follows the description in Section 3.5: curvature
(1/50) sin(2 pi s / 100 m) between s = 30 and 430 m.)"""
import itertools, json, math, os, sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from avsim import Path, simulate, metrics
import run_campaign as RC

def path_tune():
    kf = lambda s: (1 / 50.0) * math.sin(2 * math.pi * (s - 30) / 100.0) if 30 <= s <= 430 else 0.0
    return Path(kf, 500.0, smooth=2.0)

def job(args):
    lam, ay, tau = args
    G = dict(RC.G); G['rls'] = dict(lam=lam, ay_min=ay, tau=tau)
    J = []
    for v in (12.0, 18.0):
        pa = path_tune()
        o = simulate('PIDRLS', pa, lambda t: v, T=pa.s[-1] / v, gains=G, seed=7, nn_kw=RC.NN)
        m = metrics(o, t_from=1.0)
        J.append(m['lat_rmse'] + 0.01 * m['steer_rate_rms_dps'])
    return dict(lam=lam, ay_min=ay, tau=tau, J=float(np.mean(J)))

if __name__ == '__main__':
    grid = list(itertools.product([0.99, 0.995, 0.998, 0.999], [0.5, 1.0, 2.0], [0.1, 0.2, 0.5]))
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(job, grid))
    df = pd.DataFrame(rows).sort_values('J'); df.to_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'rls_tuning.csv'), index=False)
    print(df.head(8).to_string())
