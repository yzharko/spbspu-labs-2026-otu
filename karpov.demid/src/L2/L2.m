function data = L2(draw, useSimulink)
if nargin < 1, draw = true; end
if nargin > 1 && useSimulink
    data = run_simulink();
    return
end
if exist('OCTAVE_VERSION','builtin'), pkg load control; end
A = [-1 -4 0; 0 0 1; 10 -107 -3];
B = [1; 0; 15]; C = [1 -8 0]; D = 1;
original = ss(A,B,C,D);
equivalent = tf([1 5 -7 -6],[1 4 110 147]);
data.t = (0:.001:10)';
signals = [ones(size(data.t)), 100*double(data.t < .01), sin(data.t)];
labels = {'Скачок','Импульс единичной площади','Синусоида'};
for k = 1:3
    input = signals(:,k);
    models = {original,equivalent};
    for j = 1:2
        discrete = c2d(models{j},.001,'zoh');
        data.y(:,j,k) = lsim(discrete,input,data.t);
    end
    data.error(k) = max(abs(data.y(:,1,k)-data.y(:,2,k)));
    if draw
        figure; plot(data.t,data.y(:,1,k),data.t,data.y(:,2,k),'--');
        grid on; xlabel('t, с'); ylabel('y'); title(labels{k});
        legend('Исходная схема','Эквивалентное звено');
    end
end
data.impulse = impulse(ss(A,B,C,0),data.t);
data.delta = D;
assert(max(data.error)<1e-7);
disp(data.error);
end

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
