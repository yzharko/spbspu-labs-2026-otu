clear;
clc;
close all;

Go = tf(1, [1 1 1]);
sigma_req = 5;
tp_req = 2.5;

G_closed = feedback(Go, 1);
t = (0:0.001:12)';
[y, t] = step(G_closed, t);
S = stepinfo(y, t, dcgain(G_closed));
e = dcgain(feedback(1, Go));

fprintf('Исходная система, полюса:\n');
disp(pole(G_closed));
fprintf('Устойчивость: %d, tп = %.4f с, sigma = %.4f %%, ошибка = %.4f\n\n', ...
    isstable(G_closed), S.SettlingTime, S.Overshoot, e);

t0 = 2*pi/(3*sqrt(3));
m = exp(-t0/2);
h0 = 1 - m;
L = t0 - h0/m;
T = 1/m;

Kp = 1.2*T/L;
Ti = 2*L;
Td = 0.5*L;

C = pid(Kp, Kp/Ti, Kp*Td);
G_zn = feedback(C*Go, 1);
[y_zn, ~] = step(G_zn, t);
S_zn = stepinfo(y_zn, t, dcgain(G_zn));
e_zn = dcgain(feedback(1, C*Go));

fprintf('Зиглер - Николс: L = %.4f с, T = %.4f с\n', L, T);
fprintf('Kp = %.4f, Ti = %.4f с, Td = %.4f с\n', Kp, Ti, Td);
fprintf('Полюса:\n');
disp(pole(G_zn));
fprintf('Устойчивость: %d, tп = %.4f с (норма: %d), sigma = %.4f %% (норма: %d), ошибка = %.4f\n\n', ...
    isstable(G_zn), S_zn.SettlingTime, S_zn.SettlingTime <= tp_req, ...
    S_zn.Overshoot, S_zn.Overshoot <= sigma_req, e_zn);

Ca = pidtune(Go, 'PID', 9, pidtuneOptions('PhaseMargin', 85));
G_auto = feedback(Ca*Go, 1);
[y_auto, ~] = step(G_auto, t);
S_auto = stepinfo(y_auto, t, dcgain(G_auto));
e_auto = dcgain(feedback(1, Ca*Go));

fprintf('Автонастройка: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
    Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('Полюса:\n');
disp(pole(G_auto));
fprintf('Устойчивость: %d, tп = %.4f с (норма: %d), sigma = %.4f %% (норма: %d), ошибка = %.4f\n\n', ...
    isstable(G_auto), S_auto.SettlingTime, S_auto.SettlingTime <= tp_req, ...
    S_auto.Overshoot, S_auto.Overshoot <= sigma_req, e_auto);

[gm_zn, pm_zn, ~, wc_zn] = margin(C*Go);
[gm_auto, pm_auto, ~, wc_auto] = margin(Ca*Go);

fprintf('Зиглер - Николс: запас по усилению = %.4f дБ, запас по фазе = %.4f град., частота среза = %.4f рад/с\n', ...
    20*log10(gm_zn), pm_zn, wc_zn);
fprintf('pidtune: запас по усилению = %.4f дБ, запас по фазе = %.4f град., частота среза = %.4f рад/с\n', ...
    20*log10(gm_auto), pm_auto, wc_auto);

t_run = 0:0.01:5;
[h, t_run] = step(Go, t_run);

figure('Color', 'w');
plot(t_run, h, 'LineWidth', 1.5);
hold on;
plot([L, L+T], [0, 1], '--', 'LineWidth', 1.5);
plot(t0, h0, 'ko', 'MarkerFaceColor', 'k');
yline(1, 'k:');
grid on;
xlabel('t, с');
ylabel('h_o(t)');
title('Разгон объекта и касательная');
legend('Разгон объекта', 'Касательная', 'Точка перегиба', ...
    'Установившееся значение', 'Location', 'southeast');

figure('Color', 'w');
plot(t, y_zn, t, y_auto, 'LineWidth', 1.5);
hold on;
yline(1, 'k:');
grid on;
xlabel('t, с');
ylabel('h(t)');
title('Сравнение переходных характеристик ПИД-регуляторов');
legend('Зиглер - Николс', 'pidtune', 'Установившееся значение', ...
    'Location', 'southeast');

