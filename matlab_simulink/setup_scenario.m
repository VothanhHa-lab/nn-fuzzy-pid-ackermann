function [Pn, Pt, Gc, Sc, Sp, SIM] = setup_scenario(scen, ctrl, seed, aw)
%SETUP_SCENARIO  Workspace data for one run (same definitions as experiments.py).
%   scen : 'S1','S2','S3','S4a','S4b','S5a','S5b','S6'
%   ctrl : 'PID','FPID','NNFPIDg','NNFPID','SMC','MPC'
%   seed : 1..5 (NN initial weights identical to Python; sensor noise uses
%          MATLAB's generator, so individual runs differ slightly from Python)
%   aw   : true/false, back-calculation anti-windup (default true)
if nargin < 3, seed = 1; end
if nargin < 4, aw = true; end
D = load('nnfpid_data.mat');
P0 = D.P0; Gc = D.G;
Pn = P0; Pt = P0;
v = []; vt = 0; vv = []; T = []; Y0 = 0;
Sp = struct('mass_t', -1, 'mass_new', P0.m, 'gust_F', 0, 'gust_t0', 0, 'gust_t1', 0, ...
            'slope', 0, 'slope_t0', inf, 'slope_t1', -inf);
switch scen
    case 'S1', pk = 'S1'; v = 15;
    case 'S2', pk = 'S2'; vt = [0 5 20]; vv = [6 10 7]; T = 35; Pt.mu = 0.7;
        Sp.mass_t = 12; Sp.mass_new = 1500;
    case 'S3', pk = 'S3'; v = 15; T = 30;
        Sp.gust_F = 2000; Sp.gust_t0 = 6; Sp.gust_t1 = 10;
        Sp.slope = atan(0.06); Sp.slope_t0 = 14; Sp.slope_t1 = 24;
    case 'S4a', pk = 'S4'; v = 12; Pt.mu = 0.9;
    case 'S4b', pk = 'S4'; v = 12; Pt.mu = 0.4;
    case 'S5a', pk = 'S5a'; v = 7;
    case 'S5b', pk = 'S5b'; v = 12;
    case 'S6', pk = 'S6'; v = 10; Y0 = 1.5;
        Pn.delta_max = deg2rad(10); Pn.delta_rate = deg2rad(20); Pt = Pn;
    otherwise, error('Unknown scenario %s', scen);
end
pa = D.PATHS.(pk);
if ~isempty(v), vt = 0; vv = v; end
if isempty(T), T = pa.s(end) / vv(1); end
modes = struct('PID', 1, 'FPID', 2, 'NNFPIDg', 3, 'NNFPID', 4, 'SMC', 5, 'MPC', 6);
if ~isfield(modes, ctrl), error('Unknown controller %s.', ctrl); end
% LTV-MPC settings of the paper (Table 3): prediction step, horizon, weights
Gc.mpc = struct('Tp', 0.05, 'N', 20, 'q', [5; 0.5; 2.5; 0.5; 0], 'r', 1.0, 'rd', 80.0);
Sc = struct();
Sc.ps = pa.s(:); Sc.pk = pa.k(:); Sc.ppsi = pa.psi(:); Sc.px = pa.x(:); Sc.py = pa.y(:);
Sc.ds = double(pa.ds); Sc.n = numel(Sc.ps);
Sc.vt = vt(:); Sc.vv = vv(:);
Sc.Ts = 0.01;
Sc.sig = [0.02; 0.02; 0.003; 0.05; 0.05; 0.005];
Sc.mode = modes.(ctrl);
Sc.aw = double(aw);
Sc.nout = 5; if strcmp(ctrl, 'NNFPIDg'), Sc.nout = 3; end
Sc.W1L = D.NNINIT.(sprintf('lat_s%d', seed));
Sc.W1V = D.NNINIT.(sprintf('lon_s%d', seed));
Sc.RULES = D.RULES;
v0 = vv(1);
SIM.Ts = 0.01; SIM.T = T; SIM.s_end = Sc.ps(end);
SIM.x0 = [0; Y0; 0; v0; 0; 0; 0; Pt.f_roll * Pt.m * Pt.g + 0.5 * Pt.rho_air * Pt.CdA * v0 ^ 2];
SIM.noise_seed = 1000 * seed + (1:6)';
end
