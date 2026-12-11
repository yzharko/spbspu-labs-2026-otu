clear;
clc;
close all;

%Go(s) = 1 / ((s + 0.1)*(s + 0.5)*(s + 2))
p1 = 0.1;
p2 = 0.5;
p3 = 2.0;

sigma_req = 10;
tp_req = 2.0;

t_orig = linspace(0, 35, 2000);
t_crit = linspace(0, 25, 2000);
t_zn = linspace(0, 25, 2000);
t_cmp = linspace(0, 45, 2500);
line_width = 1.5;

%% Исследование исходной замкнутой системы
s = tf('s');
W_plant = 1 / ((s + p1) * (s + p2) * (s + p3));
W_orig = feedback(W_plant, 1);

poles_orig = pole(W_orig);
stable_orig = isstable(W_orig);
info_orig = stepinfo(W_orig);
y_inf_orig = dcgain(W_orig);
err_orig = 1 - y_inf_orig;
[Gm_orig, Pm_orig] = margin(W_plant);

[y_orig, t_o] = step(W_orig, t_orig);

figure('Name', 'Исходная замкнутая система', 'Color', 'w');
hold on;
grid on;
box on;

plot(t_o, y_orig, 'LineWidth', line_width, 'DisplayName', 'h_{исх}(t)');
yline(y_inf_orig, 'k--', 'DisplayName', 'Установившееся значение');
yline(1.0, 'r:', 'DisplayName', 'Заданное значение');
xline(info_orig.SettlingTime, 'b:', 'DisplayName', ...
    sprintf('t_п = %.2f с', info_orig.SettlingTime));

xlabel('Время t, с');
ylabel('h_{исх}(t)');
title('Переходный процесс исходной замкнутой системы');
legend('show', 'Location', 'best');
hold off;

%% Расчет ПИД-регулятора по второму методу
[K_cr, ~, omega_cr, ~] = margin(W_plant);
T_cr = 2 * pi / omega_cr;

W_crit = feedback(K_cr * W_plant, 1);
[y_crit, t_c] = step(W_crit, t_crit);

figure('Name', 'Критическое усиление', 'Color', 'w');
hold on;
grid on;
box on;

plot(t_c, y_crit, 'LineWidth', line_width, ...
    'DisplayName', sprintf('K_{кр} = %.2f', K_cr));
yline(dcgain(W_crit), 'k:', 'HandleVisibility', 'off');

xlabel('Время t, с');
ylabel('h_{кр}(t)');
title('Незатухающие колебания при критическом коэффициенте усиления');
legend('show', 'Location', 'best');
hold off;

Kp_zn = 0.6 * K_cr;
Ti_zn = 0.5 * T_cr;
Td_zn = 0.125 * T_cr;

Ki_zn = Kp_zn / Ti_zn;
Kd_zn = Kp_zn * Td_zn;

C_zn = pid(Kp_zn, Ki_zn, Kd_zn);

%% Моделирование системы с ПИД-регулятором
W_loop_zn = C_zn * W_plant;
W_cl_zn = feedback(W_loop_zn, 1);

poles_zn = pole(W_cl_zn);
stable_zn = isstable(W_cl_zn);
info_zn = stepinfo(W_cl_zn);
err_zn = 1 - dcgain(W_cl_zn);
[Gm_zn, Pm_zn] = margin(W_loop_zn);

[y_zn, t_z] = step(W_cl_zn, t_zn);

figure('Name', 'ПИД-регулятор', 'Color', 'w');
hold on;
grid on;
box on;

plot(t_z, y_zn, 'LineWidth', line_width, 'DisplayName', 'ПИД');
yline(1.0, 'k--', 'DisplayName', 'Задание');
yline(1 + sigma_req / 100, 'r:', 'DisplayName', ...
    sprintf('Предел \\sigma = %g%%', sigma_req));
xline(tp_req, 'm:', 'DisplayName', sprintf('Предел t_п = %.1f с', tp_req));

xlabel('Время t, с');
ylabel('h_{ЗН}(t)');
title('Переходный процесс системы с ПИД-регулятором');
legend('show', 'Location', 'best');
hold off;

%% Автоматическая настройка pidtune и сравнение методов
C_auto = pidtune(W_plant, 'PID');
W_loop_auto = C_auto * W_plant;
W_cl_auto = feedback(W_loop_auto, 1);

poles_auto = pole(W_cl_auto);
stable_auto = isstable(W_cl_auto);
info_auto = stepinfo(W_cl_auto);
err_auto = 1 - dcgain(W_cl_auto);
[Gm_auto, Pm_auto] = margin(W_loop_auto);

[y_zn_cmp, t_m] = step(W_cl_zn, t_cmp);
[y_auto_cmp, ~] = step(W_cl_auto, t_cmp);

figure('Name', 'Сравнение методов настройки ПИД', 'Color', 'w');
hold on;
grid on;
box on;

plot(t_m, y_zn_cmp, 'b', 'LineWidth', line_width, ...
    'DisplayName', 'Зиглер - Николс');
plot(t_m, y_auto_cmp, 'r', 'LineWidth', line_width, ...
    'DisplayName', 'Автонастройка pidtune');
yline(1.0, 'k:', 'HandleVisibility', 'off');
yline(1 + sigma_req / 100, 'k--', 'DisplayName', ...
    sprintf('Предел \\sigma = %g%%', sigma_req));
xline(tp_req, 'g--', 'DisplayName', sprintf('Предел t_п = %.1f с', tp_req));

xlabel('Время t, с');
ylabel('h(t)');
title('Сравнение переходных характеристик систем с ПИД-регуляторами');
legend('show', 'Location', 'best');
hold off;

%% Вывод сводных числовых результатов
fprintf('Исходная замкнутая система\n');
fprintf('  Устойчива: %d\n', stable_orig);
fprintf('  Полюса:\n');
for k = 1:numel(poles_orig)
    fprintf('    s%d = % .4f %+.4fj\n', k, real(poles_orig(k)), imag(poles_orig(k)));
end
fprintf('  y_уст = %.4f, ошибка = %.4f\n', y_inf_orig, err_orig);
fprintf('  t_п = %.4f с, sigma = %.2f %%\n', info_orig.SettlingTime, info_orig.Overshoot);
fprintf('  Запасы (разомкн.): Gm = %.4f (%.2f дБ), Pm = %.2f град\n\n', ...
    Gm_orig, 20 * log10(Gm_orig), Pm_orig);

fprintf('Настройка по второму методу\n');
fprintf('  K_кр = %.4f, omega_кр = %.4f рад/с, T_кр = %.4f с\n', ...
    K_cr, omega_cr, T_cr);
fprintf('  Стандартная форма: Kp = %.4f, Ti = %.4f с, Td = %.4f с\n', ...
    Kp_zn, Ti_zn, Td_zn);
fprintf('  Параллельная форма: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
    Kp_zn, Ki_zn, Kd_zn);
fprintf('  Устойчива: %d, t_п = %.4f с (норма %d), sigma = %.2f %% (норма %d)\n', ...
    stable_zn, info_zn.SettlingTime, info_zn.SettlingTime <= tp_req, ...
    info_zn.Overshoot, info_zn.Overshoot <= sigma_req);
fprintf('  Ошибка = %.4f, Gm = %.2f дБ, Pm = %.2f град\n\n', ...
    err_zn, 20 * log10(Gm_zn), Pm_zn);

fprintf('Автоматическая настройка пидтюном\n');
fprintf('  Параллельная форма: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
    C_auto.Kp, C_auto.Ki, C_auto.Kd);
fprintf('  Устойчива: %d, t_п = %.4f с (норма: %d), sigma = %.2f %% (норма: %d)\n', ...
    stable_auto, info_auto.SettlingTime, info_auto.SettlingTime <= tp_req, ...
    info_auto.Overshoot, info_auto.Overshoot <= sigma_req);
fprintf('  Ошибка = %.4f, Gm = %.2f дБ, Pm = %.2f град\n\n', ...
    err_auto, 20 * log10(Gm_auto), Pm_auto);