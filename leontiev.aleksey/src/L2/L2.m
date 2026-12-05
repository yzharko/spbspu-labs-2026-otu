clc;
clear;
close all;

syms s
W1 = 1 / (s + 1);
W2 = 2;
W3 = 5 / (s^2 + 3*s + 2);

W_final = simplify(W2 * (W1 + W3) / (1 + W1 + W2))

[num, den] = numden(W_final);
num = sym2poly(expand(num))
den = sym2poly(expand(den))

model = 'scheme_L2';
t = (0:0.001:10)';
u = {ones(size(t)), 100 * (t < 0.01), sin(t)};
names = {'Скачок', 'Импульс', 'Синусоида'};

for k = 1:3
    simIn = Simulink.SimulationInput(model);
    simIn = simIn.setExternalInput(timeseries(u{k}, t));
    out = sim(simIn);
    y = out.yout.getElement(1).Values;
    y_eq = out.yout.getElement(2).Values;
    figure;
    plot(y.Time, y.Data, 'b', y_eq.Time, y_eq.Data, 'r--', 'LineWidth', 1.2);
    grid on;
    box on;
    title(names{k});
    xlabel('t, c');
    ylabel('y(t)');
    legend('Исходная схема', 'Эквивалентное звено');
    fprintf('%s: max |y - y_eq| = %.3e\n', names{k}, max(abs(y.Data - y_eq.Data)));
end

