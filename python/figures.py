import os as _os
_BASE = _os.path.dirname(_os.path.abspath(__file__))
_ROOT = _os.path.dirname(_BASE)
# Figure code: python figures.py draws Figs. 3-9 from ../results (run run_campaign.py first).
import numpy as np, pandas as pd, matplotlib.pyplot as plt, os
OUT = _os.path.join(_ROOT, 'results'); FIG = _os.path.join(_ROOT, 'figures'); os.makedirs(FIG, exist_ok=True)
ORDER = ['PID', 'FPID', 'NNFPID', 'SMC', 'MPC']          # time plots (ablation shown in tables/boxplots)
ORDER_ALL = ['PID', 'FPID', 'NNFPIDg', 'NNFPID', 'SMC', 'MPC']
NAMES = {'PID': 'PID', 'FPID': 'Fuzzy–PID', 'NNFPIDg': 'NN–F–PID-g', 'NNFPID': 'NN–Fuzzy–PID', 'SMC': 'SMC', 'MPC': 'LTV-MPC'}
COL = {'NNFPIDg': '#e8a39a', 'PID': '#7f7f7f', 'FPID': '#e69f00', 'NNFPID': '#c0392b', 'SMC': '#0096d6', 'MPC': '#2e8b57'}
LW = {c: 2.0 for c in COL}                               # all curves 2.0 pt
LS = {'PID': (0, (1, 1.2)), 'FPID': (0, (5, 2)), 'NNFPIDg': (0, (6, 2, 1, 2)), 'NNFPID': '-',
      'SMC': (0, (4, 1.5, 1, 1.5, 1, 1.5)), 'MPC': (0, (10, 2.5))}   # distinct dash patterns per controller

def grid_all(fig):
    for ax in fig.axes:
        ax.grid(True, which='major', color='0.82', lw=0.5, ls='-'); ax.set_axisbelow(True)

def L(scen, c, seed=1, aw=None):
    f = f'{OUT}/log_{scen}_{c}_s{seed}.npz' if aw is None else f'{OUT}/log_{scen}_{c}_aw{int(aw)}_s{seed}.npz'
    return dict(np.load(f))

def save(fig, name):
    p = f'{FIG}/{name}.png'; fig.savefig(p); return p

def fig_tracking():
    """Fig: S1 nominal, S5a hairpin, S5b slalom lateral error; 3 rows x 1 col shared style."""
    fig, axs = plt.subplots(3, 1, figsize=(7.2, 6.2), sharex=False)
    for ax, (sc, title) in zip(axs, [('S1', 'Nominal mixed path, 15 m/s, μ = 0.9 (S1)'),
                                     ('S5a', 'Hairpin, R = 15 m, 7 m/s (S5a)'),
                                     ('S5b', 'Slalom, peak curvature 1/25 m⁻¹, 12 m/s (S5b)')]):
        for c in ORDER:
            o = L(sc, c); ax.plot(o['t'], o['ey'], color=COL[c], lw=LW[c], ls=LS[c], label=NAMES[c], zorder=3 if c == 'NNFPID' else 2)
        ax.axhline(0, color='0.75', lw=0.6, zorder=0)
        ax.set_title(title); ax.set_ylabel('Lateral error (m)'); ax.margins(x=0.01, y=0.08)
    axs[-1].set_xlabel('Time (s)')
    axs[0].legend(ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.45), handlelength=2.5)
    grid_all(fig); fig.tight_layout(h_pad=0.6)
    return fig

def fig_speed():
    """Top: full speed history; bottom: zoomed windows after the acceleration and the deceleration step."""
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.45, wspace=0.28)
    ax0 = fig.add_subplot(gs[0, :]); axa = fig.add_subplot(gs[1, 0]); axd = fig.add_subplot(gs[1, 1])
    o = L('S2', 'PID'); ax0.plot(o['t'], o['vref'], color='k', lw=1.0, ls=(0, (2, 3)), label='Reference')
    for c in ORDER:
        o = L('S2', c); t = o['t']; v = o['v']
        for ax in (ax0, axa, axd):
            ax.plot(t, v, color=COL[c], lw=LW[c], ls=LS[c], label=NAMES[c] if ax is ax0 else None)
    for ax in (axa, axd):
        o = L('S2', 'PID'); ax.plot(o['t'], o['vref'], color='k', lw=1.0, ls=(0, (2, 3)))
    ax0.axvline(12, color='0.4', lw=1.0, ls=':'); ax0.text(12.2, 6.3, 'mass +25 %', fontsize=7, color='0.3')
    # zoom windows marked on the overview
    for (x0, x1) in ((5.0, 9.0), (19.5, 24.5)):
        ax0.axvspan(x0, x1, facecolor='none', edgecolor='0.35', lw=0.8, ls='--')
    ax0.text(7.0, 11.25, '(b)', fontsize=7, ha='center'); ax0.text(22.0, 11.25, '(c)', fontsize=7, ha='center')
    axa.set_xlim(5.0, 9.0); axa.set_ylim(9.0, 10.3)
    axd.set_xlim(19.5, 24.5); axd.set_ylim(6.5, 7.75)
    # minimum speed after the deceleration step (seed 1)
    mins = {}
    for c in ORDER:
        o = L('S2', c); m = (o['t'] > 20) & (o['t'] < 27); mins[c] = float(o['v'][m].min())
    txt = '\n'.join(f"{NAMES[c]}: {mins[c]:.2f} m/s" for c in ['PID', 'FPID', 'NNFPID', 'SMC', 'MPC'])
    axd.text(0.98, 0.96, 'minimum speed\n' + txt, transform=axd.transAxes, fontsize=7, ha='right', va='top',
             bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='0.6', lw=0.6))
    maxs = {}
    for c in ORDER:
        o = L('S2', c); m = (o['t'] > 5) & (o['t'] < 12); maxs[c] = float(o['v'][m].max())
    txt2 = '\n'.join(f"{NAMES[c]}: {maxs[c]:.2f} m/s" for c in ['PID', 'FPID', 'NNFPID', 'SMC', 'MPC'])
    axa.text(0.98, 0.04, 'maximum speed\n' + txt2, transform=axa.transAxes, fontsize=7, ha='right', va='bottom',
             bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='0.6', lw=0.6))
    ax0.set_ylabel('Speed (m/s)'); ax0.set_xlabel('Time (s)'); ax0.set_ylim(4.5, 11.6)
    axa.set_ylabel('Speed (m/s)')
    for ax in (axa, axd): ax.set_xlabel('Time (s)')
    ax0.set_title('(a) Speed steps 6–10–7 m/s, unannounced 25 % mass increase at 12 s, μ = 0.7')
    axa.set_title('(b) Acceleration step 6→10 m/s')
    axd.set_title('(c) Deceleration step 10→7 m/s')
    ax0.legend(ncol=3, loc='upper center', bbox_to_anchor=(0.5, 1.62), handlelength=2.5)
    grid_all(fig); return fig

def fig_disturbance():
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 4.8), sharex=True)
    for c in ORDER:
        o = L('S3', c)
        axs[0].plot(o['t'], o['ey'], color=COL[c], lw=LW[c], ls=LS[c], label=NAMES[c])
        axs[1].plot(o['t'], o['vref'] - o['v'], color=COL[c], lw=LW[c], ls=LS[c])
    # event markers instead of shaded bands
    for x in (6, 10): axs[0].axvline(x, color='k', lw=1.0, ls=(0, (4, 3)), zorder=1)
    for x in (14, 24): axs[1].axvline(x, color='k', lw=1.0, ls=(0, (4, 3)), zorder=1)
    kw = dict(fontsize=7, color='k', ha='center', va='bottom')
    axs[0].annotate('', xy=(6, 0.175), xytext=(10, 0.175), arrowprops=dict(arrowstyle='<->', lw=1.0))
    axs[0].text(8, 0.18, '2 kN gust', **kw)
    axs[1].annotate('', xy=(14, 0.27), xytext=(24, 0.27), arrowprops=dict(arrowstyle='<->', lw=1.0))
    axs[1].text(19, 0.275, '6 % grade (14–24 s)', **kw)
    # peak values during the gust (seed 1)
    pk = {}; tp = {}
    for c in ORDER:
        o = L('S3', c); m = (o['t'] > 6) & (o['t'] < 11); j = np.argmax(np.abs(o['ey'][m]))
        pk[c] = float(np.abs(o['ey'][m])[j]); tp[c] = float(o['t'][m][j])
    akw = dict(fontsize=7, ha='left', va='center')
    axs[0].annotate(f"SMC {pk['SMC']:.3f} m", xy=(tp['SMC'], pk['SMC']), xytext=(12.0, 0.165), color=COL['SMC'],
                    arrowprops=dict(arrowstyle='->', lw=0.8, color=COL['SMC']), **akw)
    axs[0].annotate(f"LTV-MPC {pk['MPC']:.3f} m", xy=(tp['MPC'], pk['MPC']), xytext=(12.0, 0.105), color=COL['MPC'],
                    arrowprops=dict(arrowstyle='->', lw=0.8, color=COL['MPC']), **akw)
    axs[0].annotate(f"PID family\n{min(pk[c] for c in ('PID','FPID','NNFPID')):.3f}–{max(pk[c] for c in ('PID','FPID','NNFPID')):.3f} m",
                    xy=(tp['NNFPID'], pk['NNFPID']), xytext=(0.2, 0.15), color=COL['NNFPID'],
                    arrowprops=dict(arrowstyle='->', lw=0.8, color=COL['NNFPID']), **akw)
    axs[0].text(13.0, -0.140, 'SMC: offset of up to 0.12 m after the gust', fontsize=7, color=COL['SMC'], ha='left', va='top')
    axs[1].text(0.3, -0.20, 'all controllers: 0.19–0.20 m/s\nat grade onset and end', fontsize=7, color='k', ha='left', va='center')
    axs[0].set_ylabel('Lateral error (m)'); axs[1].set_ylabel('Speed error (m/s)'); axs[1].set_xlabel('Time (s)')
    axs[0].set_title('Crosswind gust and road grade at 15 m/s')
    axs[0].set_ylim(-0.175, 0.22); axs[1].set_ylim(-0.26, 0.32)
    axs[0].legend(ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.42), handlelength=2.5)
    grid_all(fig); fig.tight_layout(h_pad=0.4); return fig

def fig_friction():
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True, gridspec_kw=dict(wspace=0.08))
    for j, (sc, mu) in enumerate((('S4a', 0.9), ('S4b', 0.4))):
        for c in ORDER:
            o = L(sc, c); axs[0, j].plot(o['t'], o['ey'], color=COL[c], lw=LW[c], ls=LS[c], label=NAMES[c])
        o = L(sc, 'NNFPID')
        import json as _json; K0 = _json.load(open(_os.path.join(_BASE, 'gains_certified.json')))['lat']
        for (k, ls), k0 in zip((('Kp', '-'), ('Ki', (0, (5, 2))), ('Kd', (0, (1, 1.2)))), K0):
            axs[1, j].plot(o['t'], o[k] / k0, color=COL['NNFPID'], ls=ls, lw=1.5, label=f'${k[0]}_{k[1]}/K_{{{k[1]}0}}$')
        axs[1, j].plot(o['t'], 1 + 0.008 * o['th_us'] / 0.004125874125874124, color='#2c3e50', lw=1.5, ls=(0, (6, 2, 1, 2)), label=r'$\hat K_{us}/K_{us,0}$')
        axs[1, j].axhline(0.8, color='0.6', lw=0.6); axs[1, j].axhline(1.2, color='0.6', lw=0.6)
        axs[0, j].set_title(f'S-curve, R = 40 m, 12 m/s, μ = {mu}')
        axs[1, j].set_xlabel('Time (s)')
    ylim = (min(axs[0, 0].get_ylim()[0], axs[0, 1].get_ylim()[0]), max(axs[0, 0].get_ylim()[1], axs[0, 1].get_ylim()[1]))
    for j in (0, 1): axs[0, j].set_ylim(ylim); axs[1, j].set_ylim(-1.1, 3.1)
    axs[0, 1].tick_params(labelleft=False); axs[1, 1].tick_params(labelleft=False)
    axs[0, 0].set_ylabel('Lateral error (m)'); axs[1, 0].set_ylabel('Adapted / nominal value')
    axs[0, 0].legend(ncol=5, loc='upper center', bbox_to_anchor=(1.04, 1.42), handlelength=2.5)
    axs[1, 0].legend(ncol=2, loc='upper left')
    grid_all(fig); fig.tight_layout(h_pad=0.5); return fig

def fig_mc():
    d = pd.read_csv(f'{OUT}/montecarlo_raw.csv')
    mets = [('lat_rmse', 'Lateral RMSE (m)'), ('lat_max', 'Max |lateral error| (m)'),
            ('steer_rate_rms_dps', 'RMS steering rate (°/s)'), ('E_trac_kJ', 'Traction energy (kJ)')]
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.7))
    for ax, (m, lab) in zip(axs, mets):
        data = [d[d.ctrl == c][m].values for c in ORDER_ALL]
        bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False, medianprops=dict(color='k', lw=1.5), boxprops=dict(lw=1.0), whiskerprops=dict(lw=1.0), capprops=dict(lw=1.0))
        for patch, c in zip(bp['boxes'], ORDER_ALL): patch.set_facecolor(COL[c]); patch.set_alpha(0.55)
        rng = np.random.default_rng(0)
        for i, (v, c) in enumerate(zip(data, ORDER_ALL)):
            ax.scatter(i + 1 + rng.uniform(-0.15, 0.15, len(v)), v, s=4, color=COL[c], alpha=0.6, lw=0, zorder=3)
        ax.set_xticks(range(1, 7)); ax.set_xticklabels(['PID', 'F-PID', 'NN-F-g', 'NN-F', 'SMC', 'MPC'], rotation=60)
        if m in ('lat_rmse', 'lat_max'): ax.set_yscale('log')
        ax.set_title(lab)
    grid_all(fig); fig.tight_layout(w_pad=0.6); return fig

def fig_sweeps():
    d = pd.read_csv(f'{OUT}/sweeps_raw.csv')
    spec = [('mu', 'Road friction μ'), ('mass', 'Mass / nominal'), ('speed', 'Speed (m/s)'),
            ('wind', 'Crosswind (kN)'), ('noise', 'Noise multiplier')]
    fig, axs = plt.subplots(1, 5, figsize=(7.2, 2.5), sharey=True)
    for ax, (var, lab) in zip(axs, spec):
        x = d[d['var'] == var]
        for c in ORDER:
            g = x[x.ctrl == c].groupby('val')['lat_rmse']
            vals = np.array(g.median().index); mu = g.median().values; lo = g.min().values; hi = g.max().values
            xs = vals / 1000 if var == 'wind' else vals
            ax.plot(xs, mu, color=COL[c], lw=LW[c], ls=LS[c], marker='o', ms=3, label=NAMES[c])
            ax.fill_between(xs, lo, hi, color=COL[c], alpha=0.12, lw=0)
        ax.set_xlabel(lab); ax.set_yscale('log')
    axs[0].set_ylabel('Lateral RMSE (m)')
    axs[0].legend(ncol=5, loc='upper left', bbox_to_anchor=(0.0, 1.28), handlelength=2.5)
    grid_all(fig); fig.tight_layout(w_pad=0.3); return fig

def fig_aw():
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.25))
    for ax, aw in zip(axs, (True, False)):
        for c in ['PID', 'FPID', 'NNFPID']:
            o = L('S6', c, aw=aw); ax.plot(o['t'], o['ey'], color=COL[c], lw=LW[c], ls=LS[c], label=NAMES[c])
        if aw:
            for c in ['SMC', 'MPC']:
                o = L('S6', c, aw=True); ax.plot(o['t'], o['ey'], color=COL[c], lw=LW[c], ls=LS[c], label=NAMES[c])
        ax.axhline(0, color='0.75', lw=0.6, zorder=0)
        ax.set_title('With back-calculation anti-windup' if aw else 'Without anti-windup (PID family)')
        ax.set_xlabel('Time (s)'); ax.set_xlim(0, 12)
    axs[0].set_ylabel('Lateral error (m)'); axs[1].set_ylabel('Lateral error (m)')
    axs[0].legend(loc='upper right', ncol=1)
    grid_all(fig); fig.tight_layout(); return fig


if __name__ == '__main__':
    import matplotlib
    matplotlib.use('Agg')
    plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                         'savefig.dpi': 400, 'savefig.bbox': 'tight'})
    for fn in (fig_tracking, fig_speed, fig_disturbance, fig_friction, fig_mc, fig_sweeps, fig_aw):
        f = fn(); print(save(f, fn.__name__)); plt.close(f)
