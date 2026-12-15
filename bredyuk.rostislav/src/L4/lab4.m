clc;
clear;
close all;

s = tf('s');
W = 10/(s^5 + 3*s^4 + 2*s^3 + 2*s^2 + s + 1);
W_closed = feedback(W, 1);

[num, den] = tfdata(W, 'v');
[num_cl, den_cl] = tfdata(W_closed, 'v');

%% Критерий Гурвица
H_open = hurwitz(den);
d_open = zeros(1, 5);
for k = 1:5
    d_open(k) = det(H_open(1:k, 1:k));
end
H_open
d_open

H_closed = hurwitz(den_cl);
d_closed = zeros(1, 5);
for k = 1:5
    d_closed(k) = det(H_closed(1:k, 1:k));
end
H_closed
d_closed

%% Построение годографа Найквиста
figure('Color', 'w');
nyquist(W);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы W(s)');

figure('Color', 'w');
nyquist(W); grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-2 12]); ylim([-8 8]);
title('Область критической точки');

%% Построение кривой Михайлова
D = round(den_cl, 10);

w = 0:0.01:2;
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

figure('Color', 'w');
plot(real(Djw), imag(Djw), 'b-', 'LineWidth', 1.8); hold on;
plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g', ...
     'MarkerSize', 8);
plot([0 0], [-1 3], 'k:', 'LineWidth', 0.8);
plot([-2 25], [0 0], 'k:', 'LineWidth', 0.8);
xlim([-2 25]); ylim([-1 3]);
grid on; box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова, начальный участок');

%% Прямая проверка устойчивости
p_open = roots(den)
p_closed = roots(den_cl)

t = 0:0.01:30;
figure('Color', 'w');
step(W, t); grid on;
title('Переходный процесс разомкнутой системы');

figure('Color', 'w');
step(W_closed, 0:0.01:10); grid on;
title('Переходный процесс замкнутой системы');

function H = hurwitz(a)
    n = length(a) - 1;
    H = zeros(n);
    for i = 1:n
        for j = 1:n
            k = 2*j - i;
            if k >= 0 && k <= n
                H(i, j) = a(k + 1);
            end
        end
    end
end
