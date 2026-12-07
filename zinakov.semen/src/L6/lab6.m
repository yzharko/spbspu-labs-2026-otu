clear; 
clc; 
close all;

s = tf('s');
Go = 1 / ((s + 0.1)^2 * (s + 1));
sigma_req = 5;
t_p_req = 15;

G_closed = feedback(Go, 1);
S = stepinfo(G_closed);
err_orig = dcgain(feedback(1, Go));

fprintf('=== 1. Оценка исходной замкнутой системы ===\n');
fprintf('Полюса: '); fprintf('%.4f  ', pole(G_closed)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
        S.SettlingTime, S.Overshoot, err_orig);

t_step = 0:0.01:100;
y_open = step(Go, t_step);
K_stat = dcgain(Go);


dy = gradient(y_open, t_step);
[max_slope, idx_inf] = max(dy);
t_inf = t_step(idx_inf);
y_inf = y_open(idx_inf);

L = t_inf - y_inf / max_slope;
t_K = t_inf + (K_stat - y_inf) / max_slope;
T = t_K - L;

Kp_first_method = 1.2 * T / L;
Ti_first_method = 2 * L;
Td_first_method = 0.5 * L;

Kp = Kp_first_method;
Ti = Ti_first_method;
Td = Td_first_method;
Ki = Kp / Ti;
Kd = Kp * Td;

fprintf('=== 2. Настройка ПИД методом Зиглера-Николса (Метод 1) ===\n');
fprintf('Точка перегиба: t = %.4f c, y = %.4f\n', t_inf, y_inf);
fprintf('Метод 1: L = %.5f c, T = %.5f c\n', L, T);
fprintf('         Kp = %.5f, Ti = %.5f c, Td = %.5f c\n\n', Kp, Ti, Td);

figure('Name', 'Метод 1 Зиглера-Николса: S-кривая', 'Color', 'w');
plot(t_step, y_open, 'b-', 'LineWidth', 1.5); hold on;
t_tan = linspace(max(0, L - 2), t_K + 5, 200);
y_tan = y_inf + max_slope * (t_tan - t_inf);
plot(t_tan, y_tan, 'g--', 'LineWidth', 1.3);
yline(K_stat, 'k--', 'LineWidth', 1);
yline(0, 'k--', 'LineWidth', 0.8);
xline(t_K, 'r--', 'LineWidth', 1.2);
plot(t_inf, y_inf, 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 6);
plot(L, 0, 'o', 'Color', [1 0.5 0], 'MarkerFaceColor', [1 0.5 0], 'MarkerSize', 6);
plot(t_K, K_stat, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
ylim([-5, 108]);
grid on;
title('Реакция разомкнутой системы G_o(s) и определение параметров L и T');
xlabel('t, с');
ylabel('h(t)');
legend('G_o(s) (ступенчатая реакция)', 'Касательная в точке перегиба', ...
       'Уровень K = 100', 'Ось времени', 'Граница L + T', ...
       sprintf('Перегиб: (%.2f, %.2f)', t_inf, y_inf), ...
       sprintf('L = %.4f с', L), ...
       sprintf('L+T = %.4f с (T = %4f c)', t_K, T), 'Location', 'southeast');

C = pid(Kp, Ki, Kd);
W_closed_zn = feedback(C * Go, 1);
Sp = stepinfo(W_closed_zn);
err_zn = dcgain(feedback(1, C * Go));
[Gm_zn, Pm_zn, ~, ~] = margin(C * Go);

fprintf('=== 3. Оценка системы с ПИД-регулятором (Зиглер-Николс) ===\n');
fprintf('C(s) = %.5f + %.5f/s + %.5f*s\n', Kp, Ki, Kd);
fprintf('t_п = %.5f c (Соблюдение требования <= %d: %d), sigma = %.2f %% (Соблюдение требования <= %d: %d), ошибка = %.4f\n\n', ...
        Sp.SettlingTime, t_p_req, Sp.SettlingTime <= t_p_req, ...
        Sp.Overshoot, sigma_req, Sp.Overshoot <= sigma_req, ...
        err_zn);

figure('Name', 'Исходная система vs ПИД (Зиглер-Николс)', 'Color', 'w');
t_cmp1 = 0:0.02:30;
plot(t_cmp1, step(G_closed, t_cmp1), 'b-', 'LineWidth', 1.3); hold on;
plot(t_cmp1, step(W_closed_zn, t_cmp1), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5);
ylim([-2, 3]);
grid on;
title('Реакция замкнутой системы до и после введения ПИД-регулятора');
xlabel('t, с');
ylabel('h(t)');
legend('Исходная W_{замк}', 'Скорректированная W_{замк} (З-Н)', 'Location', 'best');

opts = pidtuneOptions('PhaseMargin', 65);
Ca = pidtune(Go, 'PID', 0.5, opts);
W_closed_auto = feedback(Ca * Go, 1);
Sa = stepinfo(W_closed_auto);
err_auto = dcgain(feedback(1, Ca * Go));
[Gm_auto, Pm_auto, ~, ~] = margin(Ca * Go);

fprintf('=== 4. Автоматическая настройка с помощью pidtune ===\n');
fprintf('Автоматическая настройка: Kp = %.5f, Ki = %.5f, Kd = %.5f | t_п = %.5f c, sigma = %.2f %%, ошибка = %.4f\n', ...
        Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, Sa.Overshoot, err_auto);
fprintf('Запасы устойчивости (З-Н):          Gm = %.2f дБ, Pm = %.2f град\n', 20*log10(Gm_zn), Pm_zn);
fprintf('Запасы устойчивости (Автонастройка): Gm = %.2f дБ, Pm = %.2f град\n', 20*log10(Gm_auto), Pm_auto);

figure('Name', 'Зиглер-Николс vs Автонастройка', 'Color', 'w');
t_cmp2 = 0:0.05:60;
plot(t_cmp2, step(W_closed_zn, t_cmp2), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5); hold on;
plot(t_cmp2, step(W_closed_auto, t_cmp2), 'g-', 'LineWidth', 1.8);
yline(1, 'k:', 'LineWidth', 1);
grid on;
title('Реакция системы: Зиглер-Николс vs Автонастройка (pidtune)');
xlabel('t, с');
ylabel('h(t)');
legend('Метод Зиглера-Николса', 'Автоматическая настройка (pidtune)', 'Location', 'best');

figure('Name', 'ЛАЧХ и ЛФЧХ: сравнение запасов устойчивости', 'Color', 'w');
w_grid = logspace(-3, 4, 1000);
[mag_zn, phase_zn] = bode(C * Go, w_grid);
[mag_auto, phase_auto] = bode(Ca * Go, w_grid);

subplot(2, 1, 1);
semilogx(w_grid, 20*log10(squeeze(mag_zn)), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5); hold on;
semilogx(w_grid, 20*log10(squeeze(mag_auto)), 'g-', 'LineWidth', 1.5);
yline(0, 'k--', 'LineWidth', 0.8);
grid on;
title('ЛАЧХ разомкнутой системы');
xlabel('Частота, рад/с');
ylabel('Амплитуда, дБ');
legend('Метод Зиглера-Николса', 'Автонастройка', 'Location', 'best');

subplot(2, 1, 2);
semilogx(w_grid, squeeze(phase_zn), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5); hold on;
semilogx(w_grid, squeeze(phase_auto), 'g-', 'LineWidth', 1.5);
yline(-180, 'k--', 'LineWidth', 0.8);
grid on;
title('ЛФЧХ разомкнутой системы');
xlabel('Частота, рад/с');
ylabel('Фаза, град');
legend('Метод Зиглера-Николса', 'Автонастройка', 'Location', 'best');
