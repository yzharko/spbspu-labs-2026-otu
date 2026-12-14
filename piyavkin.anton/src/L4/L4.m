clc;
clear;
close all;

s = tf('s');
A = s^4 + 5*s^3 + 5*s^2 + 3*s + 1;
W_open = 2/A;
W_closed = feedback(W_open, 1);

[num_open, den_open] = tfdata(W_open, 'v');
[num_closed, den_closed] = tfdata(W_closed, 'v');

H_open = hurwitz_matrix(den_open);
H_closed = hurwitz_matrix(den_closed);
D_open = leading_minors(H_open);
D_closed = leading_minors(H_closed);

fprintf('Характеристический полином разомкнутой системы:\n');
disp(den_open);
fprintf('Характеристический полином замкнутой системы:\n');
disp(den_closed);
fprintf('Главные миноры Гурвица (разомкнутая): ');
fprintf('%g ', D_open);
fprintf('\nГлавные миноры Гурвица (замкнутая):   ');
fprintf('%g ', D_closed);
fprintf('\n\n');

p_open = pole(W_open);
p_closed = pole(W_closed);
fprintf('Полюса разомкнутой системы:\n');
disp(p_open);
fprintf('Полюса замкнутой системы:\n');
disp(p_closed);
fprintf('Число полюсов в правой полуплоскости: разомкнутая — %d, замкнутая — %d.\n', ...
    nnz(real(p_open) > 0), nnz(real(p_closed) > 0));

w_axis = sqrt(3/5);
W_axis = squeeze(freqresp(W_open, w_axis));
fprintf('Пересечение Найквиста с вещественной осью: omega = %.6f рад/с, W = %.6f.\n', ...
    w_axis, real(W_axis));

figure('Color', 'w', 'Name', 'Критерий Найквиста', 'Position', [70 100 1250 470]);
subplot(1, 2, 1);
nyquist(W_open);
grid on;
hold on;
plot(-1, 0, 'r+', 'MarkerSize', 13, 'LineWidth', 2);
plot(real(W_axis), imag(W_axis), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
title('Годограф разомкнутой системы');

subplot(1, 2, 2);
nyquist(W_open);
grid on;
hold on;
plot(-1, 0, 'r+', 'MarkerSize', 13, 'LineWidth', 2);
plot(real(W_axis), imag(W_axis), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
xlim([-1.55 0.35]);
ylim([-0.65 0.65]);
title('Область критической точки (-1; j0)');

omega = linspace(0, 3.2, 5000);
D_jw = polyval(den_closed, 1i*omega);
figure('Color', 'w', 'Name', 'Критерий Михайлова', 'Position', [90 80 1250 470]);

subplot(1, 2, 1);
plot(real(D_jw), imag(D_jw), 'b', 'LineWidth', 1.5);
grid on;
box on;
hold on;
plot(real(D_jw(1)), imag(D_jw(1)), 'go', 'MarkerFaceColor', 'g');
xline(0, 'k:');
yline(0, 'k:');
xlabel('U(\omega) = Re D(j\omega)');
ylabel('V(\omega) = Im D(j\omega)');
title('Кривая Михайлова замкнутой системы');

subplot(1, 2, 2);
initial = omega <= 1.1;
plot(real(D_jw(initial)), imag(D_jw(initial)), 'b', 'LineWidth', 1.5);
grid on;
box on;
hold on;
plot(real(D_jw(1)), imag(D_jw(1)), 'go', 'MarkerFaceColor', 'g');
xline(0, 'k:');
yline(0, 'k:');
xlabel('U(\omega)');
ylabel('V(\omega)');
title('Начальный участок');

figure('Color', 'w', 'Name', 'Разомкнутая система');
step(W_open, 0:0.005:35);
grid on;
title('Переходный процесс разомкнутой системы');
xlabel('Время, с');
ylabel('y(t)');

figure('Color', 'w', 'Name', 'Замкнутая система');
step(W_closed, 0:0.005:80);
grid on;
title('Переходный процесс замкнутой системы');
xlabel('Время, с');
ylabel('y(t)');

function H = hurwitz_matrix(a)
    n = length(a) - 1;
    H = zeros(n);
    for row = 1:n
        for col = 1:n
            coefficient = 2*row - col;
            if coefficient >= 0 && coefficient <= n
                H(row, col) = a(coefficient + 1);
            end
        end
    end
end

function values = leading_minors(H)
    values = zeros(1, size(H, 1));
    for k = 1:size(H, 1)
        values(k) = det(H(1:k, 1:k));
    end
end
