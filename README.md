# NN–Fuzzy–PID path tracking for Ackermann vehicles — code and data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25001567.svg)](https://doi.org/10.5281/zenodo.25001567)

Code, parameters and raw results for the manuscript

> V. T. Ha, V. Q. Vinh, N. D. Trung, *Neural-network-enhanced Fuzzy–PID path tracking for Ackermann autonomous vehicles with projection-bounded gain adaptation: Lyapunov certification and benchmarking against MPC and sliding-mode control*, submitted to *Energy Reports* (manuscript EGYR-D-26-00675, under review).

## Contents

| Folder / file | Content |
|---|---|
| `python/avsim.py` | Vehicle plant (3-DOF single track, Pacejka tyres, actuator limits and lags, resistance, crosswind, sensor noise) and the six controllers: PID, Fuzzy–PID, NN–F–PID-g (gain adaptation only), NN–Fuzzy–PID, SMC, LTV-MPC (OSQP) |
| `python/experiments.py` | Scenarios S1–S6, Monte Carlo cases, sensitivity sweeps |
| `python/run_campaign.py` | Runs all simulations, writes `results/` |
| `python/lmi_stability.py`, `python/certify.py` | Closed-loop matrices and the LMI certificate (Theorem 1, Table 4) |
| `python/certify_discrete.py` | Sampled-data LMI check with the derivative-filter state (Section 4.4) → `results/certificate_discrete.csv` |
| `python/run_fuzzy_eval.py` | Fuzzy-schedule evaluation: NN-PID and NN-PID-lat (Section 5.4, Table 11) → `results/fuzzy_eval_*.csv` |
| `python/tune_rls.py`, `python/run_ablation.py` | RLS understeer estimator tuning and the feed-forward ablation (Section 5.4, Table 10) → `results/rls_tuning.csv`, `results/ablation_*.csv` |
| `python/gains_certified.json` | All tuned and certified parameters used in the paper (Table 3) |
| `python/make_tables.py`, `python/figures.py`, `python/analyse.py` | Tables 5–9 and Figs. 3–9 from `results/` |
| `python/mc_envelope.py` | Classification of the Monte Carlo failures against the certified envelope (Section 5.3) → `results/mc_envelope.csv` |
| `python/certificate/` | Intermediate outputs of the certification runs |
| `c/nnfpid.c`, `c/timing_c.txt` | C implementation of one steering-loop step and its timing (Table 9) |
| `results/` | Raw per-run results (CSV) behind every table and figure |
| `matlab_simulink/` | MATLAB R2024a / Simulink version of the plant and all six controllers (see `README_VI.md`) |

## Reproduce

```bash
pip install -r requirements.txt
cd python
python run_campaign.py scen     # deterministic scenarios S1-S5 (5 seeds)
python run_campaign.py aw       # actuator-limit / anti-windup study S6
python run_campaign.py mc       # 60-case Monte Carlo study
python run_campaign.py sweep    # one-factor sensitivity sweeps
python run_campaign.py timing   # Python execution time
python certify.py               # LMI certificate (Table 4)
python certify_discrete.py      # sampled-data certificate (Section 4.4)
python tune_rls.py              # RLS parameter grid (separate tuning path)
python run_ablation.py scen     # PID+RLS and NN-PID, scenarios (Table 10)
python run_ablation.py mc       # PID+RLS and NN-PID, Monte Carlo (Table 10)
python run_fuzzy_eval.py scen   # fuzzy-schedule evaluation, scenarios incl. S2 speed metrics (Table 11)
python run_fuzzy_eval.py aw     # fuzzy-schedule evaluation, actuator-limit test S6
python run_fuzzy_eval.py mc     # fuzzy-schedule evaluation, Monte Carlo
python make_tables.py           # LaTeX tables -> ../tables
python figures.py               # Figs. 3-9 -> ../figures
python mc_envelope.py           # Monte Carlo envelope check (Section 5.3)
gcc -O2 -o nnfpid ../c/nnfpid.c -lm && ./nnfpid   # C timing (Table 9)
```

All results in the paper were produced with Python 3.13 and the package versions in `requirements.txt`. Each scenario uses fixed random seeds, so the CSV files in `results/` are reproduced exactly; execution times depend on the machine.

The MATLAB port reproduces the Python results to within 0.05% when it is given the same noise sequence (`matlab_simulink/verify_port_no_simulink.m`).

## Licence

Code: MIT licence (`LICENSE`). Data in `results/`: CC BY 4.0.

## Contact

Vo Thanh Ha, University of Transport and Communications, Hanoi, Vietnam — vothanhha.ktd@utc.edu.vn
