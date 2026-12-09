"""Generate LaTeX tables from the campaign CSVs (numbers copied programmatically)."""
import os as _os
_BASE = _os.path.dirname(_os.path.abspath(__file__))
_ROOT = _os.path.dirname(_BASE)

import pandas as pd, numpy as np, json, os
from scipy.stats import wilcoxon
OUT = _os.path.join(_ROOT, 'results'); TAB = _os.path.join(_ROOT, 'tables'); _os.makedirs(TAB, exist_ok=True)
ORDER = ['PID', 'FPID', 'NNFPIDg', 'NNFPID', 'SMC', 'MPC']
HDR = ['PID', 'F-PID', 'NN-F-PID-g', '\\textbf{NN-F-PID}', 'SMC', 'MPC']
SCN = {'S1': 'S1 nominal, 15 m/s', 'S2': 'S2 speed steps + mass', 'S3': 'S3 gust + grade',
       'S4a': 'S4a S-curve, $\\mu=0.9$', 'S4b': 'S4b S-curve, $\\mu=0.4$', 'S5a': 'S5a hairpin, 7 m/s',
       'S5b': 'S5b slalom, 12 m/s'}

def fmt(m, s, nd=3, best=False):
    t = f'{m:.{nd}f}' if s is None else f'{m:.{nd}f}$\\pm${s:.{nd}f}'
    return f'\\textbf{{{t}}}' if best else t

def tab_scen():
    d = pd.read_csv(f'{OUT}/scenarios_raw.csv')
    g = d.groupby(['scenario', 'ctrl'])
    m, s = g.mean(numeric_only=True), g.std(numeric_only=True)
    rows = []
    for metric, lab, nd in (('lat_rmse', 'RMSE $e_y$ (m)', 3), ('lat_max', 'max $|e_y|$ (m)', 3)):
        rows.append(f'\\multicolumn{{7}}{{l}}{{\\emph{{{lab}}}}}\\\\')
        for sc in SCN:
            vals = [m.loc[(sc, c), metric] for c in ORDER]
            b = int(np.argmin(vals))
            cells = [fmt(m.loc[(sc, c), metric], None, nd, i == b) for i, c in enumerate(ORDER)]
            rows.append(SCN[sc] + ' & ' + ' & '.join(cells) + '\\\\')
    rows.append('\\multicolumn{7}{l}{\\emph{RMS steering rate ($^\\circ$/s), mean over S1--S5}}\\\\')
    sr = [m.xs(c, level='ctrl')['steer_rate_rms_dps'].mean() for c in ORDER]
    rows.append('all scenarios & ' + ' & '.join(f'{v:.1f}' for v in sr) + '\\\\')
    body = '\n'.join(rows)
    t = f"""\\begin{{table*}}[t]\\centering\\footnotesize
\\caption{{Deterministic scenarios: mean over 5 sensor-noise seeds (standard deviations are below 3\\% of the mean except where stated in the text). Bold: best per row. NN-F-PID-g: gain adaptation only (ablation); NN-F-PID: proposed (gain + feed-forward adaptation).}}\\label{{tab:scen}}
\\begin{{tabular}}{{lcccccc}}\\toprule
Scenario & {' & '.join(HDR)}\\\\\\midrule
{body}
\\bottomrule\\end{{tabular}}\\end{{table*}}
"""
    open(f'{TAB}/tab_scen.tex', 'w').write(t)
    return m, s

def tab_speed(m, s):
    cols = [('v_rmse', 'Speed RMSE (m/s)', 2), ('step1_overshoot_pct', 'Overshoot, step from 6 to 10 m/s (\\%)', 1), ('step1_settle_s', 'Settling to 2\\%, step from 6 to 10 m/s (s)', 2),
            ('load_max_dev', 'Max $|e_v|$ after +25\\% mass (m/s)', 3), ('step2_overshoot_pct', 'Overshoot, step from 10 to 7 m/s (\\%)', 1),
            ('step2_settle_s', 'Settling to 2\\%, step from 10 to 7 m/s (s)', 2),
            ('E_trac_kJ', 'Traction energy (kJ)', 1)]
    rows = []
    for k, lab, nd in cols:
        vals = [m.loc[('S2', c), k] for c in ORDER]; b = int(np.argmin(vals))
        rows.append(lab + ' & ' + ' & '.join(fmt(v, None, nd, i == b) for i, v in enumerate(vals)) + '\\\\')
    t = f"""\\begin{{table}}[t]\\centering\\footnotesize\\setlength{{\\tabcolsep}}{{3pt}}
\\caption{{Speed loop in S2 (steps 6--10--7 m/s, +25\\% mass at $t=12$ s unknown to the controllers, $\\mu=0.7$); mean over 5 seeds.}}\\label{{tab:speed}}
\\begin{{tabular}}{{lcccccc}}\\toprule
Metric & {' & '.join(HDR)}\\\\\\midrule
{chr(10).join(rows)}
\\bottomrule\\end{{tabular}}\\end{{table}}
"""
    open(f'{TAB}/tab_speed.tex', 'w').write(t)

def tab_aw():
    a = pd.read_csv(f'{OUT}/antiwindup_raw.csv')
    g = a.groupby(['ctrl', 'aw']).mean(numeric_only=True)
    rows = []
    for c in ORDER:
        for aw in (True, False):
            if (c, aw) not in g.index: continue
            r = g.loc[(c, aw)]
            rows.append(f"{HDR[ORDER.index(c)]} & {'yes' if aw else 'no'} & {r.settle_01m_s:.2f} & {r.overshoot_m:.2f} & {r.lat_rmse:.3f} & {100*r.sat_frac:.0f}\\\\")
    t = f"""\\begin{{table}}[t]\\centering\\footnotesize
\\caption{{Actuator-limit study S6: initial offset 1.5 m, $\\delta_{{\\max}}=10^\\circ$, $\\dot\\delta_{{\\max}}=20^\\circ$/s, 10 m/s; mean over 3 seeds. Settling: last time $|e_y|>0.1$ m. Saturation: share of samples with $|\\delta_c|=\\delta_{{\\max}}$.}}\\label{{tab:aw}}
\\begin{{tabular}}{{llcccc}}\\toprule
Controller & Anti-windup & Settling (s) & Overshoot (m) & RMSE $e_y$ (m) & Saturated (\\%)\\\\\\midrule
{chr(10).join(rows)}
\\bottomrule\\end{{tabular}}\\end{{table}}
"""
    open(f'{TAB}/tab_aw.tex', 'w').write(t)

def tab_mc():
    d = pd.read_csv(f'{OUT}/montecarlo_raw.csv')
    d['fail'] = (d['progress'] < 0.95) | d['diverged'] | (d['lat_max'] > 1.0)
    pf = d.pivot_table(index='i', columns='ctrl', values='fail')
    okc = pf[pf.sum(axis=1) == 0].index; allfail = int((pf.sum(axis=1) == len(ORDER)).sum())
    piv = d.pivot_table(index='i', columns='ctrl', values='lat_rmse')
    sub = d[d.i.isin(okc)]
    rows = []
    for c in ORDER:
        x = d[d.ctrl == c]; xs = sub[sub.ctrl == c]; n = len(xs)
        mu, sd = xs.lat_rmse.mean(), xs.lat_rmse.std(ddof=1); ci = 1.96 * sd / np.sqrt(n)
        if c != 'NNFPID':
            p = wilcoxon(piv['NNFPID'], piv[c]).pvalue
            rel = np.median((piv['NNFPID'] - piv[c]) / piv[c]) * 100; win = (piv['NNFPID'] < piv[c]).mean() * 100
            cmp = f'{rel:+.1f} & {win:.0f} & {p:.1e}'
        else:
            cmp = '-- & -- & --'
        rows.append(f"{HDR[ORDER.index(c)]} & {x.lat_rmse.median():.3f} & {np.percentile(x.lat_rmse,90):.3f} & {mu:.3f} [{mu-ci:.3f}, {mu+ci:.3f}] & {xs.lat_max.mean():.3f} & {x.steer_rate_rms_dps.mean():.1f} & {int(x.fail.sum())} & {cmp}\\\\")
    t = f"""\\begin{{table*}}[t]\\centering\\footnotesize\\setlength{{\\tabcolsep}}{{4pt}}
\\caption{{Monte Carlo study: 60 random cases, identical for all controllers ($\\mu\\sim U[0.4,1]$; mass and yaw inertia $\\times U[0.8,1.3]$; cornering stiffness $\\times U[0.7,1.1]$; speed $U[8,18]$ m/s capped at $\\sqrt{{0.7\\mu g R_{{\\min}}}}$; 4-s crosswind gust $U[0,2]$ kN at a random time; independent noise seed) on the S-curve path. Median and 90th percentile over all 60 cases; mean with 95\\% CI and mean peak error over the {len(okc)} cases that no controller failed. Fail: progress $<95\\%$, divergence or $|e_y|>1$ m ({allfail} cases fail for every controller). Last three columns: paired comparison of NN-F-PID with the row controller over all 60 cases (median relative change of RMSE, share of cases in which NN-F-PID is better, Wilcoxon signed-rank $p$).}}\\label{{tab:mc}}
\\begin{{tabular}}{{lccccccccc}}\\toprule
 & \\multicolumn{{2}}{{c}}{{RMSE $e_y$, all (m)}} & RMSE, common (m) & max$|e_y|$ & $\\dot\\delta_{{\\rm rms}}$ & Fail & \\multicolumn{{3}}{{c}}{{NN-F-PID vs.\\ row}}\\\\\\cmidrule(lr){{2-3}}\\cmidrule(lr){{8-10}}
Controller & median & P90 & mean [95\\% CI] & (m) & ($^\\circ$/s) & (of 60) & $\\Delta$ (\\%) & better (\\%) & $p$\\\\\\midrule
{chr(10).join(rows)}
\\bottomrule\\end{{tabular}}\\end{{table*}}
"""
    open(f'{TAB}/tab_mc.tex', 'w').write(t)
    return d

def tab_timing():
    tm = pd.read_csv(f'{OUT}/timing_python.csv').groupby('ctrl').mean(numeric_only=True)
    c = open(_os.path.join(_ROOT, 'c', 'timing_c.txt')).read().strip().split('\n')
    cvals = [dict(x.split(' ')[i:i+2] for i in range(0, 12, 2)) for x in [l for l in c if l.startswith('calls')]]
    rows = []
    for k in ORDER:
        r = tm.loc[k]
        rows.append(f"{HDR[ORDER.index(k)]} (Python) & {r.mean_us:.1f} & {r.median_us:.1f} & {r.p99_us:.1f} & {r.max_us:.0f}\\\\")
    mean_ns = np.mean([float(v['mean_ns']) for v in cvals]); med = np.mean([float(v['median_ns']) for v in cvals])
    p99 = np.mean([float(v['p99_ns']) for v in cvals]); mx = max(float(v['max_ns']) for v in cvals)
    rows.append(f"NN-F-PID step (C, -O2) & {mean_ns/1e3:.2f} & {med/1e3:.2f} & {p99/1e3:.2f} & {mx/1e3:.0f}\\\\")
    t = f"""\\begin{{table}}[t]\\centering\\footnotesize
\\caption{{Execution time of one control step (both loops; $\\mu$s). Python: measured in closed loop in S1, 5 runs $\\times$ 2,000 steps, CPython 3.13, single thread. C: one steering-loop step of the NN--Fuzzy--PID, $10^6$ calls $\\times$ 3 runs, gcc 13.3 -O2, numerically identical to the Python reference (max.\\ difference $5\\times10^{{-13}}$). Host: Intel Xeon @ 2.10 GHz (cloud VM, 2 vCPU), non-real-time Linux; the maxima include operating-system pre-emption and are not WCET bounds.}}\\label{{tab:timing}}
\\begin{{tabular}}{{lcccc}}\\toprule
Implementation & mean & median & P99 & max\\\\\\midrule
{chr(10).join(rows)}
\\bottomrule\\end{{tabular}}\\end{{table}}
"""
    open(f'{TAB}/tab_timing.tex', 'w').write(t)

if __name__ == '__main__':
    m, s = tab_scen(); tab_speed(m, s); tab_aw()
    if os.path.exists(f'{OUT}/montecarlo_raw.csv'): tab_mc()
    if os.path.exists(_os.path.join(_ROOT, 'c', 'timing_c.txt')): tab_timing()
    print('tables written')
