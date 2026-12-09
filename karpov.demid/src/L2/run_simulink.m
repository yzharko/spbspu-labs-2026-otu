function errors = run_simulink()
model = 'variant2';
load_system(fullfile(fileparts(mfilename('fullpath')),[model '.slx']));
t = (0:0.001:10)';
signals = [ones(size(t)), 100*double(t < .01), sin(t)];
for k = 1:3
    input = Simulink.SimulationInput(model);
    input = input.setVariable('excitation',[t signals(:,k)]);
    input = input.setModelParameter('StopTime','10','Solver','ode4', ...
        'SolverType','Fixed-step','FixedStep','0.0001', ...
        'ReturnWorkspaceOutputs','on');
    result = sim(input);
    y = result.get('responses');
    errors(k) = max(abs(y(:,1)-y(:,2)));
end
disp(errors);
assert(max(errors)<1e-6);
end