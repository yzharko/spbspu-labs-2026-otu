clear;
clc;
close all;

s = tf('s');
Go = 2 / (s * (s + 1) * (s + 8));
sigma_req = 5;
t_p_req = 1.5;
G_closed = feedback(Go,1);
S = stepinfo(G_closed);
fprintf('Полюса: '); fprintf('%.3f  ', pole(G_closed)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
        S.SettlingTime, S.Overshoot, dcgain(feedback(1,Go)));
figure(1);
step(G_closed);
grid on;
title('Переходная характеристика исходной замкнутой системы');
xlabel('Время, с');
ylabel('Выходной сигнал');

[Kcr, ~, Wcg, ~] = margin(Go);
Tcr = 2*pi/Wcg;
Kp_second_method = 0.6*Kcr;  
Ti_second_method = 0.5*Tcr;
Td_second_method = 0.125*Tcr;
fprintf('Метод 2: K_кр = %.4f, T_кр = %.4f c\n', Kcr, Tcr);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n', Kp_second_method, Ti_second_method, Td_second_method);
G_critical = feedback(Kcr * Go, 1);
t = 0:0.01:4*Tcr;
figure(2);
step(G_critical, t);
grid on;
xlabel('Время, с');
ylabel('Выходной сигнал');
title('Незатухающие колебания при критическом усилении');
C = pid(Kp_second_method, Kp_second_method/Ti_second_method, Kp_second_method*Td_second_method);
G_pid = feedback(C*Go,1);
Sp = stepinfo(G_pid);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp_second_method, Kp_second_method/Ti_second_method, Kp_second_method*Td_second_method);
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
        Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
        Sp.Overshoot,    Sp.Overshoot <=  sigma_req, ...
        dcgain(feedback(1,C*Go)));

Ca = pidtune(Go, 'PID');
G_auto = feedback(Ca*Go,1);
Sa = stepinfo(G_auto);
fprintf('Устойчивость после автоматической настройки: %d\n', ...
        isstable(G_auto));
fprintf('Установившаяся ошибка: %.4f\n', ...
        dcgain(feedback(1, Ca*Go)));
fprintf('Автоматическая настройка:\n');
fprintf('Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
        Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('t_п = %.4f c (Соблюдение требования: %d)\n', ...
        Sa.SettlingTime, Sa.SettlingTime <= t_p_req);

fprintf('sigma = %.2f %% (Соблюдение требования: %d)\n', ...
        Sa.Overshoot, Sa.Overshoot <= sigma_req);
figure(3);
step(G_pid, G_auto);
grid on;

legend('Метод Циглера-Николса', ...
       'Автоматическая настройка PID', ...
       'Location', 'best');
title('Сравнение переходных характеристик');
xlabel('Время, с');
ylabel('Выходной сигнал');
