clear;
clc;
close all;

%% Исходная система
K = 50;
T = [0.2 0.1 0.04];
settlingLimit = 0.5;
peakLimit = 1.2;
overshootLimit = 20;
settlingBand = 0.02;

s = tf('s');
W_open = K / (s * (T(1) * s + 1) * (T(2) * s + 1) * (T(3) * s + 1));
W_closed = feedback(W_open, 1);

D = [prod(T) T(1) * T(2) + T(1) * T(3) + T(2) * T(3) sum(T) 1 K];
H = [D(2) D(4) 0 0;
    D(1) D(3) D(5) 0;
    0 D(2) D(4) 0;
    0 D(1) D(3) D(5)];
minors = zeros(1, 4);
for k = 1:4
    minors(k) = det(H(1:k, 1:k));
end

disp('Миноры Гурвица исходной замкнутой системы:');
disp(minors);
disp('Полюса исходной замкнутой системы:');
disp(pole(W_closed));
[gainMarginInitial, phaseMarginInitial, phaseFrequencyInitial, crossoverInitial] = margin(W_open);

out = fullfile(fileparts(mfilename('fullpath')), 'results_L5');
if ~isfolder(out)
    mkdir(out);
end

%% Параметры желаемой частотной характеристики
phaseMarginTarget = 60;
phaseAngle = (90 - phaseMarginTarget) / 3;
crossoverTarget = K * cosd(phaseAngle)^3;
correctedTimeConstant = tand(phaseAngle) / crossoverTarget;
cornerInitial = 1 ./ T;
cornerDesired = 1 / correctedTimeConstant;

%% Геометрическое вычитание и последовательное корректирующее устройство
w = unique([logspace(-1, 4, 2500) cornerInitial cornerDesired crossoverTarget]);
L_initial = 20 * log10(K ./ w);
for k = 1:3
    L_initial = L_initial - 20 * log10(max(1, w * T(k)));
end
L_desired = 20 * log10(K ./ w) ...
    - 60 * log10(max(1, w * correctedTimeConstant));
L_corrector = L_desired - L_initial;

W_ku = (T(1) * s + 1) * (T(2) * s + 1) * (T(3) * s + 1) ...
    / (correctedTimeConstant * s + 1)^3;
W_final = minreal(W_ku * W_open);
W_closed_final = feedback(W_final, 1);

%% Проверка скорректированной системы
[gainMarginFinal, phaseMarginFinal, phaseFrequencyFinal, crossoverFinal] = margin(W_final);
[peakGain, peakFrequency] = getPeakGain(W_closed_final, 1e-8);
timeInitial = (0:0.002:2)';
timeFinal = (0:0.0001:0.3)';
responseFinal = step(W_closed_final, timeFinal);
quality = stepinfo(responseFinal, timeFinal, dcgain(W_closed_final), ...
    'SettlingTimeThreshold', settlingBand);

disp('Постоянная времени и частота сопряжения желаемой системы:');
disp([correctedTimeConstant cornerDesired]);
disp('Полюса скорректированной замкнутой системы:');
disp(pole(W_closed_final));
fprintf('Исходная САУ: частота среза %.6f рад/с, запас по фазе %.6f град.\n', ...
    crossoverInitial, phaseMarginInitial);
fprintf('Скорректированная САУ: частота среза %.6f рад/с, запас по фазе %.6f град.\n', ...
    crossoverFinal, phaseMarginFinal);
fprintf('Запасы по амплитуде до и после коррекции: %.6f и %.6f дБ.\n', ...
    20 * log10(gainMarginInitial), 20 * log10(gainMarginFinal));
fprintf('Tпп = %.6f с (не более %.2f с), M = %.6f (не более %.2f).\n', ...
    quality.SettlingTime, settlingLimit, peakGain, peakLimit);
fprintf('Перерегулирование %.6f %% (не более %.0f %%).\n', ...
    quality.Overshoot, overshootLimit);
fprintf('Частота резонансного пика %.6f рад/с.\n', peakFrequency);

%% Частотные и переходные характеристики
fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 380], 'DefaultAxesFontSize', 12);
step(W_closed, 'b', timeInitial);
grid on;
xlabel('t');
ylabel('h(t)');
title('Исходная замкнутая система');
exportgraphics(fig, fullfile(out, 'step_initial.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 620], 'DefaultAxesFontSize', 12);
bode(W_open, 'b', W_final, 'r', w);
grid on;
title('Исходная и желаемая разомкнутые системы');
legend('Исходная', 'Желаемая', 'Location', 'southwest');
exportgraphics(fig, fullfile(out, 'frequency_open.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 620], 'DefaultAxesFontSize', 12);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;
semilogx(w, L_initial, 'b-', w, L_desired, 'r-', 'LineWidth', 1.4);
yline(0, ':', 'HandleVisibility', 'off');
grid on;
ylabel('L, дБ');
title('Асимптотические ЛАЧХ');
legend('Исходная', 'Желаемая', 'Location', 'southwest');
nexttile;
bodemag(W_ku, 'r--', w);
hold on;
semilogx(w, L_corrector, 'b-', 'LineWidth', 1.4);
grid on;
xlabel('\omega');
ylabel('L_{ку}');
title('Геометрическое вычитание ЛАЧХ');
legend('Точная ЛАЧХ ПКУ', 'Разность асимптот', 'Location', 'northwest');
exportgraphics(fig, fullfile(out, 'synthesis.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 400], 'DefaultAxesFontSize', 12);
step(W_closed_final, 'r', timeFinal);
hold on;
yline(1, ':', 'HandleVisibility', 'off');
yline([1 - settlingBand, 1 + settlingBand], '--', 'HandleVisibility', 'off');
xline(quality.SettlingTime, ':', 'T_{пп}', 'LabelOrientation', 'horizontal');
grid on;
xlabel('t');
ylabel('h(t)');
title('Скорректированная замкнутая система');
exportgraphics(fig, fullfile(out, 'step_final.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 620], 'DefaultAxesFontSize', 12);
bode(W_closed_final, 'r', w);
grid on;
title('Скорректированная замкнутая система');
exportgraphics(fig, fullfile(out, 'frequency_closed.png'), 'Resolution', 185);
close(fig);

fprintf('Графики сохранены в %s\n', out);
