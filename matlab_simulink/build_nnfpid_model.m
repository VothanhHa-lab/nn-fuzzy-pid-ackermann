function build_nnfpid_model(mdl)
%BUILD_NNFPID_MODEL  Create nnfpid_ackermann.slx programmatically (MATLAB R2024a).
%   Blocks: Clock -> ZOH (time), Integrator (8 plant states), MATLAB Function
%   "Plant" (nnfpid_plant), ZOH (state sampling), Random Number (sensor noise),
%   MATLAB Function "Controller" (nnfpid_controller), To Workspace loggers.
%   Solver: fixed-step ode4 (RK4), step 2 ms; controller at Ts = 10 ms.
%   Block parameters refer to the workspace variables Pn, Pt, Gc, Sc, Sp, SIM
%   created by setup_scenario.m.
if nargin < 1, mdl = 'nnfpid_ackermann'; end
if bdIsLoaded(mdl), close_system(mdl, 0); end
if exist([mdl '.slx'], 'file'), delete([mdl '.slx']); end
new_system(mdl);
set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'ode4', 'FixedStep', '0.002', ...
    'StopTime', 'SIM.T', 'EnableMultiTasking', 'off', 'AutoInsertRateTranBlk', 'on');

b = @(name) [mdl '/' name];
add_block('simulink/Sources/Clock', b('Clock'), 'Position', [30 40 60 70]);
add_block('simulink/Discrete/Zero-Order Hold', b('ZOH_t'), 'SampleTime', 'SIM.Ts', 'Position', [100 35 140 75]);
add_block('simulink/Sources/Random Number', b('Noise'), 'Mean', 'zeros(6,1)', 'Variance', 'ones(6,1)', ...
    'Seed', 'SIM.noise_seed', 'SampleTime', 'SIM.Ts', 'Position', [100 120 140 160]);
add_block('simulink/Discrete/Zero-Order Hold', b('ZOH_x'), 'SampleTime', 'SIM.Ts', 'Position', [100 200 140 240]);
add_block('simulink/User-Defined Functions/MATLAB Function', b('Controller'), 'Position', [220 90 340 210]);
add_block('simulink/User-Defined Functions/MATLAB Function', b('Plant'), 'Position', [420 90 540 210]);
add_block('simulink/Continuous/Integrator', b('Integrator'), 'InitialCondition', 'SIM.x0', ...
    'Position', [600 135 640 165]);
add_block('simulink/Sinks/To Workspace', b('log_x'), 'VariableName', 'log_x', ...
    'SaveFormat', 'Structure With Time', 'SampleTime', 'SIM.Ts', 'Position', [720 135 790 165]);
add_block('simulink/Sinks/To Workspace', b('log_u'), 'VariableName', 'log_u', ...
    'SaveFormat', 'Structure With Time', 'SampleTime', 'SIM.Ts', 'Position', [420 240 490 270]);
add_block('simulink/Sinks/To Workspace', b('log_dbg'), 'VariableName', 'log_dbg', ...
    'SaveFormat', 'Structure With Time', 'SampleTime', 'SIM.Ts', 'Position', [420 290 490 320]);

% --- code of the two MATLAB Function blocks
rt = sfroot;
m = rt.find('-isa', 'Simulink.BlockDiagram', 'Name', mdl);
ch = m.find('-isa', 'Stateflow.EMChart', 'Path', b('Controller'));
ch.Script = sprintf(['function [u, dbg] = fcn(xk, nz, tk, Pn, Gc, Sc)\n' ...
    '%% Controllers of EGYR-D-26-00675 (see nnfpid_controller.m)\n' ...
    '[u, dbg] = nnfpid_controller(xk, nz, tk, Pn, Gc, Sc);\n']);
for nm = {'Pn', 'Gc', 'Sc'}
    d = ch.find('-isa', 'Stateflow.Data', 'Name', nm{1});
    d.Scope = 'Parameter'; d.Tunable = false;
end
pl = m.find('-isa', 'Stateflow.EMChart', 'Path', b('Plant'));
pl.Script = sprintf(['function dx = fcn(x, u, tk, Pt, Sp)\n' ...
    '%% Vehicle plant (see nnfpid_plant.m)\n' ...
    'dx = nnfpid_plant(x, u, tk, Pt, Sp);\n']);
for nm = {'Pt', 'Sp'}
    d = pl.find('-isa', 'Stateflow.Data', 'Name', nm{1});
    d.Scope = 'Parameter'; d.Tunable = false;
end

% --- wiring
add_line(mdl, 'Clock/1', 'ZOH_t/1', 'autorouting', 'on');
add_line(mdl, 'Integrator/1', 'ZOH_x/1', 'autorouting', 'on');
add_line(mdl, 'ZOH_x/1', 'Controller/1', 'autorouting', 'on');
add_line(mdl, 'Noise/1', 'Controller/2', 'autorouting', 'on');
add_line(mdl, 'ZOH_t/1', 'Controller/3', 'autorouting', 'on');
add_line(mdl, 'Integrator/1', 'Plant/1', 'autorouting', 'on');
add_line(mdl, 'Controller/1', 'Plant/2', 'autorouting', 'on');
add_line(mdl, 'ZOH_t/1', 'Plant/3', 'autorouting', 'on');
add_line(mdl, 'Plant/1', 'Integrator/1', 'autorouting', 'on');
add_line(mdl, 'Integrator/1', 'log_x/1', 'autorouting', 'on');
add_line(mdl, 'Controller/1', 'log_u/1', 'autorouting', 'on');
add_line(mdl, 'Controller/2', 'log_dbg/1', 'autorouting', 'on');

set_param(mdl, 'ReturnWorkspaceOutputs', 'on');
save_system(mdl);
fprintf('Model %s.slx created.\n', mdl);
end
