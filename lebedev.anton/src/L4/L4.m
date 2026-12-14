clc;
clear;
close all;

s = tf('s');
W_open = 1/(8*s^3 + 4*s^2 + 2*s + 1);
W_closed = feedback(W_open, 1);

%% Построение годографа Найквиста
wPole = 0.5;
gap = 1e-4;

wLow  = linspace(0, wPole - gap, 2000);
wHigh = wPole + logspace(log10(gap), 2, 3000);

limits = [-50 50 -50 50;
           -5  5  -5  5];

titles = {'Годограф Найквиста разомкнутой системы W(s)', ...
          'Область критической точки'};

for k = 1:2
    figure('Color', 'w');

    nyquist(W_open, 'b', wLow);
    hold on;
    nyquist(W_open, 'g', wHigh);
    grid on;

    hCritical = plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
    hLow  = plot(NaN, NaN, 'b-');
    hHigh = plot(NaN, NaN, 'g-');

    xlim(limits(k, 1:2));
    ylim(limits(k, 3:4));
    title(titles{k});
    legend([hLow, hHigh, hCritical], ...
        '|\omega| < 0.5 рад/с', '|\omega| > 0.5 рад/с', ...
        'Критическая точка (-1; 0)', 'Location', 'best');
end

%% Построение кривой Михайлова
[~, den] = tfdata(W_closed, 'v');
D = round(den, 10);
 
% Задаём диапазон частот (при необходимости увеличиваем верхнюю границу)
w = 0:0.002:1.2;              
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
disp('Полюсы разомкнутой системы');
disp(pole(W_open));
disp('Полюсы замкнутой системы');
disp(pole(W_closed));

t = 0:0.05:80;
figure('Color', 'w');
step(W_open, t);
grid on;
title('Переходная характеристика разомкнутой системы');

figure('Color', 'w');
step(W_closed, t);
grid on;
title('Переходная характеристика замкнутой системы');
