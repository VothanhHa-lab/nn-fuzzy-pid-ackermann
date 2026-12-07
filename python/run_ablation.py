"""Feed-forward ablation (self-review M3): PID + RLS understeer estimate (no NN, no fuzzy)
and NN-PID (neural layer without the fuzzy schedule), on the same deterministic
scenarios (5 seeds) and the same 60 Monte Carlo cases as the paper."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import experiments as X
import run_campaign as RC
from avsim import metrics

NEW = ['PIDRLS', 'NNPID']

def scen(args):
    name, ctrl, seed = args
    if name == 'S4a': o = X.scenario('S4', ctrl, RC.G, seed=seed, nn_kw=RC.NN, mu=0.9, record=True)
    elif name == 'S4b': o = X.scenario('S4', ctrl, RC.G, seed=seed, nn_kw=RC.NN, mu=0.4, record=True)
    else: o = X.scenario(name, ctrl, RC.G, seed=seed, nn_kw=RC.NN, record=True)
    m = metrics(o, t_from=1.0); m.update(scenario=name, ctrl=ctrl, seed=seed, progress=o['progress'])
    return m

if __name__ == '__main__':
    part = sys.argv[1]
    if part == 'scen':
        jobs = [(s, c, sd) for s in RC.SCEN for c in NEW for sd in (1, 2, 3, 4, 5)]
        with ProcessPoolExecutor() as ex: rows = list(ex.map(scen, jobs))
        pd.DataFrame(rows).to_csv(f'{RC.OUT}/ablation_scen.csv', index=False)
    else:
        cases = [X.mc_case(i) for i in range(60)]
        jobs = [(c, case, RC.G, RC.NN) for case in cases for c in NEW]
        with ProcessPoolExecutor() as ex: rows = list(ex.map(X.run_mc, jobs))
        pd.DataFrame(rows).to_csv(f'{RC.OUT}/ablation_mc.csv', index=False)
    print(part, 'done')
