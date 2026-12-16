clc;
clear;
close all;

s = tf('s');
W_open = 2 / (s^4 + 5*s^3 + 5*s^2 + 3*s + 1);
W_closed = feedback(W_open, 1);

W_open
W_closed

H_open = [5 3 0 0;
    1 5 1 0;
    0 5 3 0;
    0 1 5 1];

H_closed = [5 3 0 0;
    1 5 3 0;
    0 5 3 0;
    0 1 5 3];

for i = 1:4
    delta_open(i) = det(H_open(1:i, 1:i));
    delta_closed(i) = det(H_closed(1:i, 1:i));
end

delta_open
delta_closed

figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы');

figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-3 2]); ylim([-2 2]);
title('Область критической точки');

[~, D] = tfdata(W_closed, 'v');
w = 0:0.005:2.2;
Djw = polyval(D, 1i*w);

figure('Color', 'w');
plot(real(Djw), imag(Djw), 'b-', 'LineWidth', 1.5);
hold on;
plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g');
plot(real(Djw(end)), imag(Djw(end)), 'rs', 'MarkerFaceColor', 'r');

text(real(Djw(1)), imag(Djw(1)), '  \omega = 0');
text(real(Djw(end)), imag(Djw(end)), '  \omega = 2.2');

xline(0, 'k:');
yline(0, 'k:');
grid on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова D(j\omega)');

disp('Полюсы разомкнутой системы:');
disp(pole(W_open));

disp('Полюсы замкнутой системы:');
disp(pole(W_closed));

t = 0:0.05:100;

figure('Color', 'w');
step(W_open, t);
grid on;
title('Переходный процесс разомкнутой системы');

figure('Color', 'w');
step(W_closed, t);
grid on;
title('Переходный процесс замкнутой системы');

figure('Color', 'w');
step(W_open, W_closed, t);
grid on;
legend('Разомкнутая', 'Замкнутая');
title('Сравнение переходных процессов');
