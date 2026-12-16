clc; clear; close all;
s = tf('s');

W_open = 1 / (s^3 + 0.1*s^2 + 0.1*s + 1);
W_closed = feedback(W_open, 1);

%% Построение годографа Найквиста
figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы W(s)');

figure('Color', 'w');
nyquist(W_open); grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-2 1.5]); ylim([-1.5 1.5]);
title('Область критической точки');

%% Построение кривой Михайлова
[num, den] = tfdata(W_closed, 'v');
D = round(den, 10); % к черту погрешности округления

w = 0:0.02:5;              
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
title('Кривая Михайлова D(j\omega) для замкнутой системы');
axis equal;

%% Прямая проверка устойчивости
figure('Color', 'w');
step(W_open);
title('Переходный процесс разомкнутой системы');
grid on;

figure('Color', 'w');
step(W_closed);
title('Переходный процесс замкнутой системы');
grid on;

disp('Полюса разомкнутой системы:');
disp(pole(W_open));
disp('Полюса замкнутой системы:');
disp(pole(W_closed));

