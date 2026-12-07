"""Summaries and statistics from the campaign CSVs (no plotting)."""
import os as _os
_BASE = _os.path.dirname(_os.path.abspath(__file__))
_ROOT = _os.path.dirname(_BASE)

import pandas as pd, numpy as np
from scipy.stats import wilcoxon
OUT = _os.path.join(_ROOT, 'results')
ORDER = ['PID', 'FPID', 'NNFPID', 'SMC', 'MPC']
NAMES = {'PID': 'PID', 'FPID': 'Fuzzy–PID', 'NNFPID': 'NN–Fuzzy–PID', 'SMC': 'SMC', 'MPC': 'LTV-MPC'}

def scen_table():
    d = pd.read_csv(f'{OUT}/scenarios_raw.csv')
    cols = ['lat_rmse', 'lat_max', 'head_rmse_deg', 'v_rmse', 'steer_rate_rms_dps', 'E_trac_kJ', 'steer_eff', 'progress']
    extra = [c for c in d.columns if c.endswith(('_settle_s', '_overshoot_pct', 'load_max_dev', 'gust_max_dev', 'gust_recovery_s', 'slope_v_dev'))]
    g = d.groupby(['scenario', 'ctrl'])[cols + extra]
    m = g.mean(); s = g.std()
    return d, m, s

def paired(d, metric, base='NNFPID', by=None):
    """Wilcoxon signed-rank of base vs each other controller, paired on case/seed."""
    res = {}
    key = 'i' if 'i' in d.columns else 'seed'
    piv = d.pivot_table(index=[key] + ([by] if by else []), columns='ctrl', values=metric)
    for c in ORDER:
        if c == base or c not in piv: continue
        x, y = piv[base].values, piv[c].values
        ok = np.isfinite(x) & np.isfinite(y)
        try:
            p = wilcoxon(x[ok], y[ok]).pvalue
        except ValueError:
            p = np.nan
        res[c] = dict(median_diff=float(np.median(x[ok] - y[ok])), rel=float(np.median((x[ok] - y[ok]) / y[ok])),
                      p=float(p), n=int(ok.sum()), win=float(np.mean(x[ok] < y[ok])))
    return res

def mc_summary():
    d = pd.read_csv(f'{OUT}/montecarlo_raw.csv')
    d['fail'] = (d['progress'] < 0.95) | d['diverged'] | (d['lat_max'] > 1.0)
    cols = ['lat_rmse', 'lat_max', 'head_rmse_deg', 'v_rmse', 'steer_rate_rms_dps', 'E_trac_kJ']
    rows = []
    for c in ORDER:
        x = d[d.ctrl == c]
        r = dict(ctrl=c, n=len(x), fail=int(x.fail.sum()))
        for k in cols:
            v = x[k].values; n = len(v); mu = v.mean(); sd = v.std(ddof=1)
            r[k + '_mean'] = mu; r[k + '_sd'] = sd; r[k + '_ci'] = 1.96 * sd / np.sqrt(n)
            r[k + '_median'] = np.median(v); r[k + '_p95'] = np.percentile(v, 95)
        rows.append(r)
    return d, pd.DataFrame(rows)

if __name__ == '__main__':
    d, m, s = scen_table()
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
    print(m.round(4))
