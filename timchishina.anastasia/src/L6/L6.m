clear;
clc;
close all;

s = tf('s');
Go = 1 / ((s + 0.1)^2 * (s + 1));

sigma_req = 5;
t_p_req = 15;

G0 = feedback(Go, 1);

fprintf('ИСХОДНАЯ СИСТЕМА\n');
fprintf('Полюса:\n');
disp(pole(G0));
fprintf('Устойчивость: %d\n', isstable(G0));

if isstable(G0)
    S0 = stepinfo(G0);
    fprintf('t_p = %.4f с\n', S0.SettlingTime);
    fprintf('sigma = %.2f %%\n', S0.Overshoot);
    fprintf('Ошибка = %.6f\n', 1 - dcgain(G0));
else
    fprintf('Время переходного процесса, перерегулирование и установившаяся ошибка не определяются.\n');
end

figure;
step(G0, 0:0.01:20);
grid on;
title('Переходный процесс исходной системы');
xlabel('Время, с');
ylabel('Амплитуда');

[Kcr, PM0, Wcr, ~] = margin(Go);
Tcr = 2*pi / Wcr;

Kp = 0.6 * Kcr;
Ti = 0.5 * Tcr;
Td = 0.125 * Tcr;
Ki = Kp / Ti;
Kd = Kp * Td;

fprintf('\nМЕТОД ЗИГЛЕРА-НИКОЛСА\n');
fprintf('Kcr = %.6f\n', Kcr);
fprintf('wcr = %.6f рад/с\n', Wcr);
fprintf('Tcr = %.6f с\n', Tcr);
fprintf('Kp = %.6f\n', Kp);
fprintf('Ti = %.6f с\n', Ti);
fprintf('Td = %.6f с\n', Td);
fprintf('Ki = %.6f\n', Ki);
fprintf('Kd = %.6f\n', Kd);

C = pid(Kp, Ki, Kd);
G_pid = feedback(C * Go, 1);
Sp = stepinfo(G_pid);

fprintf('\nСИСТЕМА С ПИД-РЕГУЛЯТОРОМ\n');
fprintf('Полюса:\n');
disp(pole(G_pid));
fprintf('Устойчивость: %d\n', isstable(G_pid));
fprintf('t_p = %.4f с, требование выполнено: %d\n', Sp.SettlingTime, Sp.SettlingTime <= t_p_req);
fprintf('sigma = %.2f %%, требование выполнено: %d\n', Sp.Overshoot, Sp.Overshoot <= sigma_req);
fprintf('Ошибка = %.6f\n', 1 - dcgain(G_pid));

figure;
step(G_pid);
grid on;
title('Переходный процесс системы с ПИД-регулятором');
xlabel('Время, с');
ylabel('Амплитуда');

Ca = pidtune(Go, 'PID');
Ga = feedback(Ca * Go, 1);
Sa = stepinfo(Ga);

fprintf('\nАВТОМАТИЧЕСКАЯ НАСТРОЙКА PIDTUNE\n');
fprintf('Kp = %.6f\n', Ca.Kp);
fprintf('Ki = %.6f\n', Ca.Ki);
fprintf('Kd = %.6f\n', Ca.Kd);
fprintf('Полюса:\n');
disp(pole(Ga));
fprintf('Устойчивость: %d\n', isstable(Ga));
fprintf('t_p = %.4f с, требование выполнено: %d\n', Sa.SettlingTime, Sa.SettlingTime <= t_p_req);
fprintf('sigma = %.2f %%, требование выполнено: %d\n', Sa.Overshoot, Sa.Overshoot <= sigma_req);
if isstable(Ga)
    fprintf('Ошибка = %.6f\n', 1 - dcgain(Ga));
else
    fprintf('Установившаяся ошибка не определяется.\n');
end

figure;
step(G_pid, Ga);
grid on;
title('Сравнение методов настройки ПИД-регулятора');
xlabel('Время, с');
ylabel('Амплитуда');
legend('Зиглер-Николс', 'Автонастройка pidtune', 'Location', 'best');

[GM_zn, PM_zn] = margin(C * Go);
[GM_auto, PM_auto] = margin(Ca * Go);

fprintf('\nЗАПАСЫ УСТОЙЧИВОСТИ\n');
fprintf('Исходная: GM = %.6f (%.4f дБ), PM = %.4f град.\n', Kcr, 20*log10(Kcr), PM0);
fprintf('Зиглер-Николс: GM = %.6f (%.4f дБ), PM = %.4f град.\n', GM_zn, 20*log10(GM_zn), PM_zn);
fprintf('pidtune: GM = %.6f (%.4f дБ), PM = %.4f град.\n', GM_auto, 20*log10(GM_auto), PM_auto);