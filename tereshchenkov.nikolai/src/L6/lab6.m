clear;
clc;
close all;

Go = tf(1, [1 1 1]);
sigma_req = 5;
t_p_req = 2.5;

%% 1. Оценка исходной замкнутой системы
G_closed = feedback(Go, 1);
t = (0:0.001:12)';
[y, t] = step(G_closed, t);
S = stepinfo(y, t, dcgain(G_closed));
fprintf('Исходная система, полюса:\n');
disp(pole(G_closed));
fprintf('Устойчивость: %d, t_п = %.4f с, sigma = %.4f %%, ошибка = %.4f\n\n', ...
    isstable(G_closed), S.SettlingTime, S.Overshoot, dcgain(feedback(1, Go)));

figure('Color', 'w');
plot(t, y, 'LineWidth', 1.5);
yline(dcgain(G_closed), 'k:');
grid on;
title('Исходная замкнутая система');
xlabel('t, с');
ylabel('h(t)');

%% 2. Настройка ПИД методом Зиглера – Николса
t0 = 2*pi/(3*sqrt(3));
m = exp(-t0/2);
h0 = 1 - m;
L = t0 - h0/m;
T = 1/m;
Kp = 1.2*T/L;
Ti = 2*L;
Td = 0.5*L;
fprintf('t0 = %.4f с, h(t0) = %.4f, h''(t0) = %.4f\n', t0, h0, m);
fprintf('L = %.4f с, T = %.4f с, Kp = %.4f, Ti = %.4f с, Td = %.4f с\n\n', ...
    L, T, Kp, Ti, Td);

t_run = 0:0.01:5;
[h, t_run] = step(Go, t_run);
figure('Color', 'w');
plot(t_run, h, 'LineWidth', 1.5);
hold on;
plot([L, L+T], [0, 1], '--', 'LineWidth', 1.5);
plot(t0, h0, 'ko', 'MarkerFaceColor', 'k');
yline(1, 'k:');
xline(L, ':', 'L', 'LabelOrientation', 'horizontal', 'LabelVerticalAlignment', 'bottom');
xline(L+T, ':', 'L+T', 'LabelOrientation', 'horizontal', 'LabelVerticalAlignment', 'bottom');
ylim([0 1.25]);
grid on;
xlabel('t, с');
ylabel('h_o(t)');
legend('Разгон объекта', 'Касательная', 'Точка перегиба', 'Location', 'southeast');

%% 3. Оценка системы с ПИД-регулятором
C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go, 1);
[yp, ~] = step(G_pid, t);
Sp = stepinfo(yp, t, dcgain(G_pid));
fprintf('Зиглер – Николс: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', C.Kp, C.Ki, C.Kd);
fprintf('Полюса:\n');
disp(pole(G_pid));
fprintf('Устойчивость: %d, t_п = %.4f с (норма: %d), sigma = %.4f %% (норма: %d), ошибка = %.4f\n\n', ...
    isstable(G_pid), Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
    Sp.Overshoot, Sp.Overshoot <= sigma_req, dcgain(feedback(1, C*Go)));

%% 4. Автоматическая настройка с помощью pidtune
Ca = pidtune(Go, 'PID', 9, pidtuneOptions('PhaseMargin', 85));
G_auto = feedback(Ca*Go, 1);
[ya, ~] = step(G_auto, t);
Sa = stepinfo(ya, t, dcgain(G_auto));
fprintf('Автонастройка: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('Полюса:\n');
disp(pole(G_auto));
fprintf('Устойчивость: %d, t_п = %.4f с (норма: %d), sigma = %.4f %% (норма: %d), ошибка = %.4f\n\n', ...
    isstable(G_auto), Sa.SettlingTime, Sa.SettlingTime <= t_p_req, ...
    Sa.Overshoot, Sa.Overshoot <= sigma_req, dcgain(feedback(1, Ca*Go)));

[gm_p, pm_p, ~, wc_p] = margin(C*Go);
[gm_a, pm_a, ~, wc_a] = margin(Ca*Go);
fprintf('Зиглер – Николс: запас по усилению = %.4f дБ, запас по фазе = %.4f град., частота среза = %.4f рад/с\n', ...
    20*log10(gm_p), pm_p, wc_p);
fprintf('Автонастройка: запас по усилению = %.4f дБ, запас по фазе = %.4f град., частота среза = %.4f рад/с\n', ...
    20*log10(gm_a), pm_a, wc_a);

figure('Color', 'w');
plot(t, yp, t, ya, 'LineWidth', 1.5);
hold on;
grid on;
yline(0.98, 'k:', 'HandleVisibility', 'off');
yline(1.02, 'k:', 'HandleVisibility', 'off');
xlim([0, ceil(max([Sp.SettlingTime, Sa.SettlingTime, t_p_req])+2)]);
xlabel('t, с');
ylabel('h(t)');
title('Сравнение настроек ПИД-регулятора');
legend('Зиглер – Николс', 'pidtune', 'Location', 'southeast');
