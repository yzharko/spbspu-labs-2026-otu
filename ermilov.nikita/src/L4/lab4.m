clear;
clc;
close all;

% Вариант 3
num_open = 1;
den_open = [0.1, 0.1, 1, 1];

% Сетки частоты (для кривой Михайлова) и времени
omega_mikh = linspace(0, 10, 1000);
t_step = linspace(0, 20, 2000);
line_width = 1.5;

W_open = tf(num_open, den_open);
W_closed = feedback(W_open, 1);

[~, den_closed_raw] = tfdata(W_closed, 'v');
den_closed = round(den_closed_raw, 10);

%% Построение годографа Найквиста разомкнутой системы
figure('Name', 'Годограф Найквиста', 'Color', 'w');
nyquist(W_open);
hold on;
grid on;

h_crit = plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', line_width, ...
    'DisplayName', 'Критическая точка (-1; j0)');

xlim([-4, 3]);
ylim([-4, 4]);
title('Годограф Найквиста разомкнутой системы W_{раз}(s)');
legend(h_crit, 'Location', 'best');
hold off;

%% Построение кривой Михайлова замкнутой системы
D_jw = polyval(den_closed, 1i * omega_mikh);
re_D = real(D_jw);
im_D = imag(D_jw);

figure('Name', 'Кривая Михайлова', 'Color', 'w');
hold on;
grid on;
box on;

plot(re_D, im_D, 'LineWidth', line_width, 'DisplayName', 'Годограф D(j\omega)');
plot(re_D(1), im_D(1), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 7, ...
    'DisplayName', sprintf('\\omega = %.1f рад/с', omega_mikh(1)));
plot(re_D(end), im_D(end), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 7, ...
    'DisplayName', sprintf('\\omega = %.1f рад/с', omega_mikh(end)));

xline(0, 'k:', 'HandleVisibility', 'off');
yline(0, 'k:', 'HandleVisibility', 'off');

xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова замкнутой системы D_{зам}(j\omega)');
legend('show', 'Location', 'best');
hold off;

%% Прямая проверка устойчивости
[y_open, t_o] = step(W_open, t_step);
[y_closed, t_c] = step(W_closed, t_step);

figure('Name', 'Переходные процессы', 'Color', 'w');
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(t_o, y_open, 'LineWidth', line_width);
grid on;
xlabel('Время t, с');
ylabel('h_{раз}(t)');
title('Переходный процесс разомкнутой системы W_{раз}(s)');

nexttile;
plot(t_c, y_closed, 'LineWidth', line_width);
grid on;
xlabel('Время t, с');
ylabel('h_{зам}(t)');
title('Переходный процесс замкнутой системы W_{зам}(s)');

sgtitle('Прямая проверка устойчивости при единичном ступенчатом воздействии');

% Расчет и вывод основных числовых показателей устойчивости
poles_open = pole(W_open);
poles_closed = pole(W_closed);
fprintf('Полюса разомкнутой системы\n');
for k = 1:numel(poles_open)
    fprintf('  p%d = % .4f %+.4fj\n', k, real(poles_open(k)), imag(poles_open(k)));
end

fprintf('\nПолюса замкнутой системы\n');
for k = 1:numel(poles_closed)
    fprintf('  s%d = % .4f %+.4fj\n', k, real(poles_closed(k)), imag(poles_closed(k)));
end
