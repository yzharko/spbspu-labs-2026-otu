clc;
clear;
close all;

s = tf('s');
Go = 2 / ((s + 0.2) * (s + 0.8));
sigma_req = 8;
t_p_req = 5.0;

%% 1. Исходная замкнутая система
G_closed = feedback(Go, 1);
S0 = stepinfo(G_closed);
p0 = pole(G_closed);

fprintf('Полюса: ');
fprintf('%.4f%+.4fi  ', [real(p0).'; imag(p0).']);
fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f с, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    S0.SettlingTime, S0.Overshoot, dcgain(feedback(1, Go)));

figure('Theme', 'light');
sp0 = stepplot(G_closed);
grid on;
title('Переходный процесс исходной замкнутой системы');
xlabel('Время, с');
ylabel('Выход y(t)');
sp0.Characteristics.PeakResponse.Visible = 'on';
sp0.Characteristics.SettlingTime.Visible = 'on';
sp0.Characteristics.RiseTime.Visible = 'on';

%% 2. Первый метод Зиглера-Николса
K_obj = dcgain(Go);
[y_open, t_open] = step(Go, 0:0.001:25);
[slope, idx] = max(diff(y_open) ./ diff(t_open));
t_inf = 0.5 * (t_open(idx) + t_open(idx + 1));
y_inf = 0.5 * (y_open(idx) + y_open(idx + 1));

L = t_inf - y_inf / slope;
T = K_obj / slope;

Kp = 1.2 * T / L;
Ti = 2 * L;
Td = 0.5 * L;
Ki = Kp / Ti;
Kd = Kp * Td;
C_zn = pid(Kp, Ki, Kd);

fprintf('Метод 1: L = %.4f с, T = %.4f с\n', L, T);
fprintf('         Kp = %.4f, Ti = %.4f с, Td = %.4f с\n\n', Kp, Ti, Td);

figure('Theme', 'light');
plot(t_open, y_open, [L, L + T], [0, K_obj], '--', 'LineWidth', 1.2);
grid on;
yline(K_obj, ':', 'HandleVisibility', 'off');
xlabel('Время, с');
ylabel('Выход y(t)');
title('Переходная характеристика объекта и касательная');
legend('Объект G_o(s)', 'Касательная в точке перегиба', 'Location', 'southeast');

%% 3. Замкнутая система с регулятором Зиглера-Николса
G_zn = feedback(C_zn * Go, 1);
S_zn = stepinfo(G_zn);

fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Ki, Kd);
fprintf('t_п = %.4f с (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
    S_zn.SettlingTime, S_zn.SettlingTime <= t_p_req, ...
    S_zn.Overshoot, S_zn.Overshoot <= sigma_req, ...
    dcgain(feedback(1, C_zn * Go)));

figure('Theme', 'light');
sp_zn = stepplot(G_zn);
grid on;
title('Переходный процесс системы с ПИД-регулятором (Зиглер-Николс)');
xlabel('Время, с');
ylabel('Выход y(t)');
sp_zn.Characteristics.PeakResponse.Visible = 'on';
sp_zn.Characteristics.SettlingTime.Visible = 'on';
sp_zn.Characteristics.RiseTime.Visible = 'on';

%% 4. Автоматическая настройка ПИД-регулятора
C_auto = pidtune(Go, 'PID');
G_auto = feedback(C_auto * Go, 1);
S_auto = stepinfo(G_auto);

fprintf('Автоматическая настройка: Kp = %.4f, Ki = %.4f, Kd = %.4f | t_п = %.4f с, sigma = %.2f %%\n\n', ...
    C_auto.Kp, C_auto.Ki, C_auto.Kd, S_auto.SettlingTime, S_auto.Overshoot);

%% 5. Сравнение настроек
[GM_zn, PM_zn] = margin(C_zn * Go);
[GM_auto, PM_auto] = margin(C_auto * Go);
fprintf('Запас устойчивости (Зиглер-Николс): GM = %.2f дБ, PM = %.2f град.\n', 20*log10(GM_zn), PM_zn);
fprintf('Запас устойчивости (pidtune):       GM = %.2f дБ, PM = %.2f град.\n', 20*log10(GM_auto), PM_auto);

figure('Theme', 'light');
sp_cmp = stepplot(G_zn, G_auto);
grid on;
title('Переходные характеристики замкнутых систем с ПИД');
xlabel('Время, с');
ylabel('Выход y(t)');
legend('Зиглер-Николс', 'Автонастройка pidtune', 'Location', 'best');
sp_cmp.Characteristics.PeakResponse.Visible = 'on';
sp_cmp.Characteristics.SettlingTime.Visible = 'on';
