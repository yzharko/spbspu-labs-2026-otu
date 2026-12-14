
clear;
clc;
close all;

% ЛР №6, вариант 7
s = tf('s');
Go = 2/(s*(s + 1)*(s + 8));

t_p_req = 1.5;
sigma_req = 5;

% 1. Исходная замкнутая система
G0 = feedback(Go, 1);
S0 = stepinfo(G0);
e0 = dcgain(feedback(1, Go));

% 2. Метод Зиглера — Николса
[Kcr, ~, Wcr, ~] = margin(Go);
Tcr = 2*pi/Wcr;

Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;

Czn = pid(Kp, Kp/Ti, Kp*Td);
Gzn = feedback(Czn*Go, 1);
Szn = stepinfo(Gzn);
eZN = dcgain(feedback(1, Czn*Go));
[GmZN, PmZN] = margin(Czn*Go);

% 3. Автоматическая настройка pidtune
Ca = pidtune(Go, 'PID');
Ga = feedback(Ca*Go, 1);
Sa = stepinfo(Ga);
eA = dcgain(feedback(1, Ca*Go));
[GmA, PmA] = margin(Ca*Go);

% 4. Ручная корректировка ПИД
Cc = pid(14, 1, 18);
Gc = feedback(Cc*Go, 1);
Sc = stepinfo(Gc);
eC = dcgain(feedback(1, Cc*Go));
[GmC, PmC] = margin(Cc*Go);

% 5. Результаты
fprintf('ЛР №6, вариант 7\n');
fprintf('Требования: tп <= %.1f с, sigma <= %.1f %%\n\n', ...
    t_p_req, sigma_req);

fprintf('Исходная система. Полюса: ');
fprintf('%.3f  ', pole(G0));
fprintf('\nУстойчива: %d, tп = %.4f с, sigma = %.2f %%, ошибка = %.5f\n\n', ...
    isstable(G0), S0.SettlingTime, S0.Overshoot, e0);

fprintf('Зиглер — Николс: Kкр = %.4f, Tкр = %.4f с\n', Kcr, Tcr);
fprintf('Kp = %.4f, Ti = %.4f с, Td = %.4f с\n', Kp, Ti, Td);
fprintf('Ki = %.4f, Kd = %.4f\n\n', Czn.Ki, Czn.Kd);

fprintf('pidtune: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
    Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('Корректировка: Kp = %.4f, Ki = %.4f, Kd = %.4f\n\n', ...
    Cc.Kp, Cc.Ki, Cc.Kd);

fprintf('                       tп, с    sigma, %%   ошибка     PM, град   GM, дБ\n');
fprintf('Зиглер — Николс       %7.4f     %7.2f    %.5f     %7.2f    %7.2f\n', ...
    Szn.SettlingTime, Szn.Overshoot, eZN, PmZN, 20*log10(GmZN));
fprintf('pidtune               %7.4f     %7.2f    %.5f     %7.2f    %7.2f\n', ...
    Sa.SettlingTime, Sa.Overshoot, eA, PmA, 20*log10(GmA));
fprintf('После корректировки   %7.4f     %7.2f    %.5f     %7.2f    %7.2f\n\n', ...
    Sc.SettlingTime, Sc.Overshoot, eC, PmC, 20*log10(GmC));

fprintf('Зиглер — Николс: время OK = %d, sigma OK = %d\n', ...
    Szn.SettlingTime <= t_p_req, Szn.Overshoot <= sigma_req);
fprintf('pidtune:         время OK = %d, sigma OK = %d\n', ...
    Sa.SettlingTime <= t_p_req, Sa.Overshoot <= sigma_req);
fprintf('Корректировка:   время OK = %d, sigma OK = %d\n', ...
    Sc.SettlingTime <= t_p_req, Sc.Overshoot <= sigma_req);

% 6. Графики
set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesColor', 'w');
set(groot, 'defaultAxesXColor', 'k');
set(groot, 'defaultAxesYColor', 'k');
set(groot, 'defaultTextColor', 'k');

outputDir = fullfile(fileparts(mfilename('fullpath')), 'plots');

t = linspace(0, 12, 2500);

f = figure('Color', 'w', 'Position', [100 100 1100 550]);
plot(t, step(G0, t), 'k', ...
     t, step(Gzn, t), 'b', ...
     t, step(Ga, t), 'r', ...
     t, step(Gc, t), 'g', 'LineWidth', 1.5);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Переходные характеристики замкнутых систем');
legend('Исходная', 'Зиглер — Николс', 'pidtune', ...
       'Корректировка', 'Location', 'best', ...
       'Color', 'white', 'TextColor', 'black');
exportgraphics(f, fullfile(outputDir, '01_step.png'), 'Resolution', 180);

t = linspace(0, 2.5, 1500);

f = figure('Color', 'w', 'Position', [100 100 1100 550]);
plot(t, step(Gzn, t), 'b', ...
     t, step(Ga, t), 'r', ...
     t, step(Gc, t), 'g', 'LineWidth', 1.5);
hold on;
yline(1, 'k--', 'HandleVisibility', 'off');
yline(1.05, 'k:', 'HandleVisibility', 'off');
xline(t_p_req, 'k:', 'HandleVisibility', 'off');
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Сравнение настроек ПИД-регулятора');
legend('Зиглер — Николс', 'pidtune', ...
       'Корректировка', 'Location', 'best', ...
       'Color', 'white', 'TextColor', 'black');
exportgraphics(f, fullfile(outputDir, '02_pid_compare.png'), 'Resolution', 180);
