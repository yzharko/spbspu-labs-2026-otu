clear;
clc;
close all;

s = tf('s');
Go = 1/((s + 0.2)^2*(s + 4));
sigma_req = 8;
t_p_req = 5;
t = 0:0.001:35;

G_closed = feedback(Go, 1);
y0 = step(G_closed, t);
S = stepinfo(y0, t, dcgain(G_closed));

disp('Полюсы исходной замкнутой системы');
disp(pole(G_closed));
fprintf('Устойчивость = %d\n', isstable(G_closed));

fmt = 'tп = %.2f с, sigma = %.2f %%, ошибка = %.4f\n';
fprintf(fmt, S.SettlingTime, S.Overshoot, 1 - dcgain(G_closed));
check = 'tп в норме = %d, sigma в норме = %d (1 = да)\n';
fprintf(check, S.SettlingTime <= t_p_req, S.Overshoot <= sigma_req);

figure;
step(G_closed, t); grid on;
title('Исходная замкнутая система');

[Kcr, Pm0, Wcg] = margin(Go);
Tcr = 2*pi/Wcg;

Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;

fprintf('Kкр = %.4f, wкр = %.4f, Tкр = %.4f с\n', Kcr, Wcg, Tcr);
fprintf('Kp = %.4f, Ti = %.4f с, Td = %.4f с\n', Kp, Ti, Td);

figure;
step(feedback(Kcr*Go, 1), 20); grid on;
title('Колебания при критическом усилении');

C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go, 1);
yp = step(G_pid, t);
Sp = stepinfo(yp, t, dcgain(G_pid));
[Gmp, Pmp] = margin(C*Go);

fprintf('ПИД Зиглера и Николса: Ki = %.4f, Kd = %.4f\n', C.Ki, C.Kd);
fprintf(fmt, Sp.SettlingTime, Sp.Overshoot, 1 - dcgain(G_pid));
fprintf(check, Sp.SettlingTime <= t_p_req, Sp.Overshoot <= sigma_req);

figure;
step(G_pid, t); grid on;
title('ПИД по Зиглеру и Николсу');

Ca0 = pidtune(Go, 'PID');
Sa0 = stepinfo(feedback(Ca0*Go, 1));
fprintf('Прямой pidtune: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
    Ca0.Kp, Ca0.Ki, Ca0.Kd);
fprintf('tп = %.2f с, sigma = %.2f %%\n', Sa0.SettlingTime, Sa0.Overshoot);

H = 1/(s*(s + 4));     
P = pidtune(H, 'P', 2);  
k = P.Kp;
Ca = pid(0.4*k, 0.04*k, k);

G_auto = feedback(Ca*Go, 1);
ya = step(G_auto, t);
Sa = stepinfo(ya, t, dcgain(G_auto));
[Gma, Pma] = margin(Ca*Go);

fprintf('Автонастройка: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
    Ca.Kp, Ca.Ki, Ca.Kd);
fprintf(fmt, Sa.SettlingTime, Sa.Overshoot, 1 - dcgain(G_auto));
fprintf(check, Sa.SettlingTime <= t_p_req, Sa.Overshoot <= sigma_req);

fprintf('Устойчивость (ЗН, авто) = %d, %d\n', ...
    isstable(G_pid), isstable(G_auto));
fprintf('Запас по усилению (исх., ЗН, авто): %.3f, %.3f, %.3f\n', ...
    Kcr, Gmp, Gma);
fprintf('Запас по фазе (град.): %.2f, %.2f, %.2f\n', Pm0, Pmp, Pma);

figure;
plot(t, yp, 'b', t, ya, 'r-.'); hold on;
y_lim = 1 + sigma_req/100;
plot([0 25], [y_lim y_lim], 'k:', [t_p_req t_p_req], [0 1.8], 'k:');
axis([0 25 0 1.8]); grid on;
xlabel('Время, с'); ylabel('Выход y(t)');
legend('Зиглер и Николс', 'Автонастройка', 'Предел 8 %', 'Предел 5 с');
