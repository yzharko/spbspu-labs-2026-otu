clear;
clc;
close all;

s = tf('s');
Go = 1/(s^2+s+1);
sigma_req = 5;
t_p_req = 2.5;

G_closed = feedback(Go,1);
S = stepinfo(G_closed);
fprintf('Полюса: '); disp(pole(G_closed).');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    S.SettlingTime, S.Overshoot, dcgain(feedback(1,Go)));

t = 0:0.001:10;
[y,t] = step(Go,t);
dy = impulse(Go,t);
[m,idx] = max(dy);

L = t(idx) - y(idx)/m;
T = dcgain(Go)/m;

Kp_first_method = 1.2*T/L;
Ti_first_method = 2*L;
Td_first_method = 0.5*L;

fprintf('Метод 1: L = %.4f c, T = %.4f c\n', L, T);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', ...
    Kp_first_method, Ti_first_method, Td_first_method);

Kp = Kp_first_method;
Ti = Ti_first_method;
Td = Td_first_method;

C = pid(Kp, Kp/Ti, Kp*Td);
Sp = stepinfo(feedback(C*Go,1));

fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('Устойчивость: %d\n', isstable(feedback(C*Go,1)));

fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
    Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
    Sp.Overshoot, Sp.Overshoot <= sigma_req, ...
    dcgain(feedback(1,C*Go)));

Ca = pidtune(Go,'PID');
Sa = stepinfo(feedback(Ca*Go,1));

fprintf('Автоматическая настройка: Kp=%.4f Ki=%.4f Kd=%.4f | t_п=%.4f c, sigma=%.2f %%\n', ...
    Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, Sa.Overshoot);

fprintf('Устойчивость: %d\n', isstable(feedback(Ca*Go,1)));
fprintf('Соблюдение требований: t_п — %d, sigma — %d\n\n', ...
    Sa.SettlingTime <= t_p_req, Sa.Overshoot <= sigma_req);

figure;
step(feedback(C*Go,1), feedback(Ca*Go,1));
grid on;
title('Переходные процессы при двух методах настройки ПИД');
xlabel('t, с');
ylabel('y(t)');
legend('Зиглер-Николс', 'Автонастройка (pidtune)', 'Location','best');

[Gm, Pm] = margin(C*Go);
[Gma, Pma] = margin(Ca*Go);

fprintf('Сравнение запасов устойчивости:\n');
fprintf('Зиглер-Николс: запас по амплитуде = %.4f дБ, запас по фазе = %.2f град.\n', ...
    20*log10(Gm), Pm);
fprintf('Автонастройка: запас по амплитуде = %.4f дБ, запас по фазе = %.2f град.\n', ...
    20*log10(Gma), Pma);