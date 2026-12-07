%RUN_ALL_COMPARE  Run S1-S5b for PID, FPID, NNFPIDg, NNFPID, SMC, MPC (seed 1) and
%   compare the lateral RMSE with the Python reference of the paper.
%   The sensor-noise realisation differs from Python (different generator), so
%   compare with the Python mean over 5 seeds; in Python the seed-to-seed spread
%   is below about 3% of the mean.
clear; close all;
scens = {'S1', 'S2', 'S3', 'S4a', 'S4b', 'S5a', 'S5b'};
ctrls = {'PID', 'FPID', 'NNFPIDg', 'NNFPID', 'SMC', 'MPC'};
ref = readtable('python_reference_mean5seeds.csv', 'TextType', 'string');
rows = {};
for i = 1:numel(scens)
    for c = 1:numel(ctrls)
        R = run_scenario(scens{i}, ctrls{c}, 1, true, false);
        k = ref.scenario == scens{i} & ref.ctrl == ctrls{c};
        py = NaN; if any(k), py = ref.lat_rmse(k); end
        rows(end + 1, :) = {scens{i}, ctrls{c}, R.lat_rmse, py, 100 * (R.lat_rmse - py) / py}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', {'scenario', 'ctrl', 'rmse_simulink', 'rmse_python_mean', 'diff_pct'});
disp(T);
writetable(T, 'compare_simulink_python.csv');
fprintf('Saved compare_simulink_python.csv\n');
