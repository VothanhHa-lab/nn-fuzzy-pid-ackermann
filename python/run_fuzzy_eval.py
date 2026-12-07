"""Evaluation of the fuzzy schedule (follow-up to the feed-forward ablation).

Controllers: NNPID (fuzzy removed in both loops) and NNPIDlat (fuzzy removed in the
steering loop only, kept in the speed loop). PID, FPID and NNFPID come from the
existing raw files (scenarios_raw.csv, montecarlo_raw.csv, antiwindup_raw.csv).

Parts:
  scen  - S1..S5b, 5 seeds, with the S2 speed-step and S3 gust metrics of run_campaign
  mc    - the 60 Monte Carlo cases (NNPIDlat only; NNPID is in ablation_mc.csv)
  aw    - S6 actuator-limit test, with and without anti-windup, 3 seeds
Outputs: results/fuzzy_eval_scen.csv, fuzzy_eval_mc.csv, fuzzy_eval_aw.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import experiments as X
import run_campaign as RC

NEW = ['NNPID', 'NNPIDlat']


def _scen_nolog(args):
    """run_campaign._scen without writing .npz logs."""
    name, ctrl, seed = args
    save = RC.np.savez_compressed
    RC.np.savez_compressed = lambda *a, **k: None
    try:
        return RC._scen(args)
    finally:
        RC.np.savez_compressed = save


def _aw_nolog(args):
    save = RC.np.savez_compressed
    RC.np.savez_compressed = lambda *a, **k: None
    try:
        return RC._aw(args)
    finally:
        RC.np.savez_compressed = save


if __name__ == '__main__':
    part = sys.argv[1]
    with ProcessPoolExecutor() as ex:
        if part == 'scen':
            jobs = [(s, c, sd) for s in RC.SCEN for c in NEW for sd in (1, 2, 3, 4, 5)]
            rows = list(ex.map(_scen_nolog, jobs))
        elif part == 'mc':
            cases = [X.mc_case(i) for i in range(60)]
            rows = list(ex.map(X.run_mc, [('NNPIDlat', case, RC.G, RC.NN) for case in cases]))
        elif part == 'aw':
            jobs = [(c, aw, sd) for c in NEW for aw in (True, False) for sd in (1, 2, 3)]
            rows = list(ex.map(_aw_nolog, jobs))
    pd.DataFrame(rows).to_csv(f'{RC.OUT}/fuzzy_eval_{part}.csv', index=False)
    print(part, 'done', len(rows))
