clear;
clc;
close all;

%% Исходная замкнутая система
s = tf('s');
Go = 1 / (s^2 + s + 1);
settlingLimit = 2.5;
overshootLimit = 5;
settlingBand = 0.02;
time = (0:0.001:20)';

G_closed = feedback(Go, 1);
responseInitial = step(G_closed, time);
qualityInitial = stepinfo(responseInitial, time, dcgain(G_closed), ...
    'SettlingTimeThreshold', settlingBand);

out = fullfile(fileparts(mfilename('fullpath')), 'results_L6');
if ~isfolder(out)
    mkdir(out);
end

%% Первый метод Зиглера - Николса
inflectionTime = 2 * pi / (3 * sqrt(3));
slope = exp(-inflectionTime / 2);
inflectionValue = 1 - slope;
L = inflectionTime - inflectionValue / slope;
T = 1 / slope;

Kp = 1.2 * T / L;
Ti = 2 * L;
Td = 0.5 * L;
Ki = Kp / Ti;
Kd = Kp * Td;
C_zn = pid(Kp, Ki, Kd);
G_zn = feedback(C_zn * Go, 1);
responseZN = step(G_zn, time);
qualityZN = stepinfo(responseZN, time, dcgain(G_zn), ...
    'SettlingTimeThreshold', settlingBand);

fprintf('Кривая разгона: L = %.6f с, T = %.6f с.\n', L, T);
fprintf('Зиглер - Николс: Kp = %.6f, Ti = %.6f с, Td = %.6f с.\n', Kp, Ti, Td);
fprintf('Параллельная форма: Ki = %.6f, Kd = %.6f.\n', Ki, Kd);

%% Автоматическая настройка ПИД-регулятора
crossoverTarget = 10;
phaseMarginTarget = 85;
options = pidtuneOptions('PhaseMargin', phaseMarginTarget, ...
    'DesignFocus', 'reference-tracking');
[C_auto, tuningInfo] = pidtune(Go, 'PID', crossoverTarget, options);
G_auto = feedback(C_auto * Go, 1);
responseAuto = step(G_auto, time);
qualityAuto = stepinfo(responseAuto, time, dcgain(G_auto), ...
    'SettlingTimeThreshold', settlingBand);

fprintf('pidtune: Kp = %.6f, Ki = %.6f, Kd = %.6f.\n', ...
    C_auto.Kp, C_auto.Ki, C_auto.Kd);
fprintf('Частота среза автонастройки %.6f рад/с.\n', tuningInfo.CrossoverFrequency);

%% Сравнение показателей качества и запасов устойчивости
names = {'Без регулятора', 'Зиглер - Николс', 'pidtune'};
systems = {G_closed, G_zn, G_auto};
loops = {Go, C_zn * Go, C_auto * Go};
quality = {qualityInitial, qualityZN, qualityAuto};

for k = 1:numel(systems)
    disp(names{k});
    disp('Полюса замкнутой системы:');
    disp(pole(systems{k}));
    [gainMargin, phaseMargin] = margin(loops{k});
    steadyError = 1 - dcgain(systems{k});
    fprintf('Устойчивость: %d, установившаяся ошибка: %.6f.\n', ...
        isstable(systems{k}), steadyError);
    fprintf('Время переходного процесса %.6f с, перерегулирование %.6f %%.\n', ...
        quality{k}.SettlingTime, quality{k}.Overshoot);
    fprintf('Требование по времени: %d; по перерегулированию: %d.\n', ...
        quality{k}.SettlingTime <= settlingLimit, quality{k}.Overshoot <= overshootLimit);
    fprintf('Запас по амплитуде %.6f дБ, по фазе %.6f град.\n\n', ...
        20 * log10(gainMargin), phaseMargin);
end

%% Переходные характеристики
fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 400], 'DefaultAxesFontSize', 12);
step(G_closed, 'b', time);
hold on;
yline(1, ':', 'Задание', 'HandleVisibility', 'off');
yline(dcgain(G_closed), '--', 'Установившийся выход', 'HandleVisibility', 'off');
grid on;
xlabel('t');
ylabel('y(t)');
title('Исходная замкнутая система');
exportgraphics(fig, fullfile(out, 'step_initial.png'), 'Resolution', 185);
close(fig);

objectTime = (0:0.005:6)';
fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 400], 'DefaultAxesFontSize', 12);
step(Go, 'b', objectTime);
hold on;
plot([L L + T], [0 1], 'r--', 'LineWidth', 1.4);
plot(inflectionTime, inflectionValue, 'ro', 'HandleVisibility', 'off');
yline(1, ':', 'HandleVisibility', 'off');
grid on;
xlabel('t');
ylabel('y_o(t)');
title('Отклик объекта и касательная');
legend('Объект', 'Касательная в первом перегибе', 'Location', 'southeast');
exportgraphics(fig, fullfile(out, 'reaction_curve.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 400], 'DefaultAxesFontSize', 12);
step(G_zn, 'b', time);
hold on;
yline(1, ':', 'HandleVisibility', 'off');
yline(1 + overshootLimit / 100, '--', 'Предел 5 %', 'HandleVisibility', 'off');
grid on;
xlabel('t');
ylabel('y(t)');
title('ПИД по методу Зиглера - Николса');
exportgraphics(fig, fullfile(out, 'step_zn.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 620], 'DefaultAxesFontSize', 12);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
step(G_zn, 'b', G_auto, 'r', time);
grid on;
ylabel('y(t)');
title('Сравнение настроек ПИД-регулятора');
legend('Зиглер - Николс', 'pidtune', 'Location', 'northeast');
nexttile;
step(G_zn, 'b', G_auto, 'r', time);
hold on;
yline([1 - settlingBand, 1 + settlingBand], ':', 'HandleVisibility', 'off');
yline(1 + overshootLimit / 100, '--', 'Предел 5 %', 'HandleVisibility', 'off');
xline(settlingLimit, ':', 'Предел 2.5 с', 'LabelOrientation', 'horizontal');
xlim([0 3]);
grid on;
xlabel('t');
ylabel('y(t)');
title('Начальный участок переходных процессов');
exportgraphics(fig, fullfile(out, 'comparison.png'), 'Resolution', 185);
close(fig);

fprintf('Графики сохранены в %s\n', out);
