clc;
clear;
close all;

s = tf('s');
Q = s^5 + 3*s^4 + 2*s^3 + 2*s^2 + s + 1
W_opened = 10 / Q;
W_closed = feedback(W_opened, 1);

%% Построение годографа Найквиста
figure('Color', 'w');
nyquist(W_opened);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы W(s)');

figure('Color', 'w');
nyquist(W_opened); grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-3 2]); ylim([-2 2]);
title('Область критической точки');

%% Построение кривой Михайлова
[num, den] = tfdata(W_opened, 'v');
D = round(den, 10);

roots_opened = roots(den);
disp(roots_opened);

w = 0:0.02:20;
Djw = polyval(D, 1i*w);

figure('Color', 'w');
plot(real(Djw), imag(Djw), 'b-', 'LineWidth', 1.8); hold on;
plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g', ...
    'MarkerSize', 8);
plot(real(Djw(end)), imag(Djw(end)), 'rs', 'MarkerFaceColor', 'r', ...
    'MarkerSize', 8);

text(real(Djw(1)),   imag(Djw(1)),   '  \omega = 0',   'Color', 'g');
text(real(Djw(end)), imag(Djw(end)), '  \omega = max', 'Color', 'r');

plot([0 0], [min(imag(Djw)) max(imag(Djw))], 'k:', 'LineWidth', 0.8);
plot([min(real(Djw)) max(real(Djw))], [0 0], 'k:', 'LineWidth', 0.8);

grid on; box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова D(j\omega)');
axis equal;

%% Прямая проверка устойчивости
t = 40:0.02:100;

[y_open, t_open] = step(W_opened, t);
[y_closed, t_closed] = step(W_closed, t);

figure('Color', 'w');
subplot(2,1,1);
plot(t_open, y_open, 'b-', 'LineWidth', 1.5);
grid on;
title('Разомкнутая система');
xlabel('Время, с'); ylabel('Амплитуда');

subplot(2,1,2);
plot(t_closed, y_closed, 'r-', 'LineWidth', 1.5);
grid on;
title('Замкнутая система');
xlabel('Время, с'); ylabel('Амплитуда');

[~, den_closed] = tfdata(W_closed, 'v');
roots_closed = roots(den_closed);
disp(roots_closed);
