clc;
clear;
close all;

s = tf('s');

W_open = 10 / (s^5 + 3*s^4 + 2*s^3 + 2*s^2 + s + 1);

W_closed = feedback(W_open, 1);

H_open = [3 2 1 0 0;
          1 2 1 0 0;
          0 3 2 1 0;
          0 1 2 1 0;
          0 0 3 2 1];

H_closed = [3 2 11 0  0;
            1 2 1  0  0;
            0 3 2  11 0;
            0 1 2  1  0;
            0 0 3  2  11];

delta_open = zeros(1, 5);
delta_closed = zeros(1, 5);
for k = 1:5
    delta_open(k) = det(H_open(1:k, 1:k));
    delta_closed(k) = det(H_closed(1:k, 1:k));
end

disp('Миноры Гурвица разомкнутой системы:');
disp(delta_open);
if all(delta_open > 0), disp('Разомкнутая система устойчива'); else, disp('Разомкнутая система неустойчива'); end

disp('Миноры Гурвица замкнутой системы:');
disp(delta_closed);
if all(delta_closed > 0), disp('Замкнутая система устойчива'); else, disp('Замкнутая система неустойчива'); end

figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы W(s)');

figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-3 2]); ylim([-2 2]);
title('Область критической точки');

[num, den] = tfdata(W_closed, 'v');
D = round(den, 10);

w = 0:0.01:3.5;
Djw = polyval(D, 1i*w);

figure('Color', 'w');
plot(real(Djw), imag(Djw), 'b-', 'LineWidth', 1.8); hold on;
plot(real(Djw(1)),   imag(Djw(1)),   'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(real(Djw(end)), imag(Djw(end)), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 8);

text(real(Djw(1)),   imag(Djw(1)),   '  \omega = 0',   'Color', [0 0.6 0], 'FontWeight', 'bold');
text(real(Djw(end)), imag(Djw(end)), '  \omega = max', 'Color', 'r',       'FontWeight', 'bold');

plot([0 0], [min(imag(Djw))-20 max(imag(Djw))+20], 'k:', 'LineWidth', 0.8);
plot([min(real(Djw))-20 max(real(Djw))+20], [0 0], 'k:', 'LineWidth', 0.8);

grid on; box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова замкнутой системы D(j\omega)');

disp('Полюса разомкнутой системы:');
disp(pole(W_open));

disp('Полюса замкнутой системы:');
disp(pole(W_closed));

t = 0:0.05:15;
[y_open, t_open] = step(W_open, t);
[y_closed, t_closed] = step(W_closed, t);

figure('Color', 'w');
subplot(2, 1, 1);
plot(t_open, y_open, 'b-', 'LineWidth', 1.6);
grid on;
xlabel('t, c');
ylabel('y_{раз}(t)');
title('Переходный процесс разомкнутой системы');

subplot(2, 1, 2);
plot(t_closed, y_closed, 'r-', 'LineWidth', 1.6);
grid on;
xlabel('t, c');
ylabel('y_{замк}(t)');
title('Переходный процесс замкнутой системы');

