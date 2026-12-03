clear;
clc;
close all;

s = tf('s');
Go = 1 / (s*(s + 0.01));
sigma_req = 5;
t_p_req = 3;

G_closed = feedback(Go,1);
S = stepinfo(G_closed);
disp('Полюса:'); disp(pole(G_closed));
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
        S.SettlingTime, S.Overshoot, dcgain(feedback(1,Go)));

figure('Name', 'Исходная замкнутая система');
step(G_closed); grid on;
title('Переходная характеристика исходной замкнутой системы');

tau = 0.1;
Go_delay = Go * exp(-tau * s);

[Kcr, ~, Wcg, ~] = margin(Go_delay);
Tcr = 2*pi/Wcg;
Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;
fprintf('Метод 2 (tau = %.2f c): K_кр = %.4f, T_кр = %.4f c\n', tau, Kcr, Tcr);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', Kp, Ti, Td);

figure('Name', 'Колебания при K_кр');
step(feedback(Kcr*Go_delay,1), 150); grid on;
title('Отклик с П-регулятором при K = K_{кр}');

C = pid(Kp, Kp/Ti, Kp*Td);
G_zn = feedback(C*Go,1);
Sp = stepinfo(G_zn);
[Gm, Pm] = margin(C*Go);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n', ...
        Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
        Sp.Overshoot,    Sp.Overshoot <= sigma_req, ...
        dcgain(feedback(1,C*Go)));
fprintf('Запас по фазе = %.2f град, запас по усилению = %.2f дБ\n\n', Pm, 20*log10(Gm));

wc_a = 10;
pm_a = 88;
Ca = pidtune(Go, 'PID', wc_a, pidtuneOptions('PhaseMargin', pm_a));
G_auto = feedback(Ca*Go,1);
Sa = stepinfo(G_auto);
[Gma, Pma] = margin(Ca*Go);
fprintf('Автоматическая настройка: Kp=%.4f Ki=%.4f Kd=%.4f | t_п=%.4f c, sigma=%.2f %%\n', ...
        Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, Sa.Overshoot);
fprintf('Запас по фазе = %.2f град, запас по усилению = %.2f дБ\n', Pma, 20*log10(Gma));

figure('Name', 'Сравнение методов настройки');
step(G_zn, G_auto, 15); grid on;
yline(1 + sigma_req/100, 'k--', 'HandleVisibility', 'off');
xline(t_p_req, 'k:', 'HandleVisibility', 'off');
legend('Зиглер-Николс', 'pidtune', 'Location', 'best');
title('Зиглер-Николс и автоматическая настройка');
