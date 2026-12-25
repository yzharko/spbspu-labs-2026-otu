clear; clc; close all

s = tf('s');
W1 = 1/(s + 1);
W2 = tf(2);
W3 = 5/(s^2 + 3*s + 2);
W4 = tf(4);

W1.InputName = 'y';  W1.OutputName = 'a';
W2.InputName = 'e2'; W2.OutputName = 'b';
W3.InputName = 'e3'; W3.OutputName = 'z';
W4.InputName = 'z';  W4.OutputName = 'r';

S1 = sumblk('y = u - r');
S2 = sumblk('e2 = a + y - r');
S3 = sumblk('e3 = b + y - z');
original = connect(W1, W2, W3, W4, S1, S2, S3, 'u', 'y');
equivalent = tf([1 4 50 47], [1 4 110 147]);

disp('Эквивалентная передаточная функция варианта 10');
equivalent
fprintf('Установившееся значение на единичную ступень: %.6f\n', dcgain(equivalent));

time = (0:0.001:8).';
pulse_width = 0.05;
inputs = [ones(size(time)), double(time < pulse_width)/pulse_width, sin(2*time)];
names = {'Единичная ступень', 'Импульс единичной площади', 'Синусоида, 2 рад/с'};

figure('Name', 'ЛР №2. Сравнение структурных схем', 'Color', 'w');
for i = 1:3
    input = inputs(:,i);
    y_original = lsim(original, input, time, 'zoh');
    y_equivalent = lsim(equivalent, input, time, 'zoh');
    difference = max(abs(y_original - y_equivalent));

    subplot(3, 1, i);
    plot(time, y_original, 'b-', time, y_equivalent, 'r--', 'LineWidth', 1.2);
    grid on
    title(names{i}); xlabel('t, с'); ylabel('y(t)');
    legend('Исходная схема', 'Эквивалентное звено', 'Location', 'best');

    fprintf('%s: максимальная разность %.3g\n', names{i}, difference);
    assert(difference < 1e-8, 'Результаты двух схем разошлись.');
end
