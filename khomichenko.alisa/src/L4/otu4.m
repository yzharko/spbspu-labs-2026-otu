clc;
clear;
close all;

syms s_sys
s = tf('s');

W_raz = 3 / (0.1*s_sys^3 + 0.01*s_sys^2 + 0.1*s_sys + 1);
W_zamk = (W_raz) / (1 + W_raz);
W_raz_tf = tf(3, [0.1 0.01 0.1 1]);
W_zamk_tf = tf(3, [0.1 0.01 0.1 4]);
simplify(W_zamk)

%% Построение годографа Найквиста разомкнутой системы
figure('Color', 'w');
nyquist(W_raz_tf);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы W(s)');

%% Построение годографа Найквиста замкнутой системы
figure('Color', 'w');
nyquist(W_zamk_tf);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста замкнутой системы W(s)');

disp('Полюса ЗАМКНУТОЙ системы:');
disp(pole(W_zamk_tf));
fprintf('\n');
disp('Полюса РАЗОМКНУТОЙ системы:');
disp(pole(W_raz_tf));

%% Построение кривой Михайлова
[num, den] = tfdata(W_zamk_tf, 'v');
D = round(den, 10);

% Задаём диапазон частот (при необходимости увеличиваем верхнюю границу)
w = 0:0.02:25;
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

%% Начальный участок кривой Михайлова
idx = w <= 1.5;

figure('Color', 'w');
plot(real(Djw(idx)), imag(Djw(idx)), 'b-', 'LineWidth', 1.8);
hold on;
plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g');
yline(0, ':k');
grid on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Начальный участок кривой Михайлова');

%% Прямая проверка устойчивости
t = 0:0.01:10;

figure('Color', 'w');
step(W_raz_tf, t);
grid on;
title('Переходный процесс разомкнутой системы');

figure('Color', 'w');
step(W_zamk_tf, t);
grid on;
title('Переходный процесс замкнутой системы');

