clear; 
clc; 
close all;

% Go(s) = 2 / (s^2 + s + 0.16);
num = 2;
den = [1 1 0.16];
Go = tf(num, den);
sigma_req = 8;
t_p_req = 5;

% 1. Оценка исходной ЗАМКНУТОЙ системы
G_closed = feedback(Go,1);
S = stepinfo(G_closed);
fprintf('Полюса: '); fprintf('%.3f  ', pole(G_closed)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    S.SettlingTime, S.Overshoot, dcgain(feedback(1,Go)));

[y, t] = step(Go);
dy = gradient(y, t);
[max_slope, idx] = max(dy);
t_inflection = t(idx);
y_inflection = y(idx);
K = dcgain(Go);

fprintf('Время перегиба: %.4f\n', t_inflection);
fprintf('Значение функции в точке перегиба: %.4f\n', y_inflection);

kas = y_inflection + max_slope * (t - t_inflection);

hold on;
step(Go);
plot(t, kas);
legend('Переходная характеристика', 'Касательная');
xlabel('Время');
ylabel('Значение');
title('Касательная к переходной функции');
grid on;

t_K = t_inflection + (K - y_inflection) / max_slope;
t_0    = t_inflection + (0 - y_inflection) / max_slope;

fprintf('Касательная пересекает y = %.2f при t = %.4f\n', K, t_K);
fprintf('Касательная пересекает y = %.2f при t = %.4f\n', 0, t_0);

% 2. Настройка ПИД методом Зиглера-Николса
% Метод 1 (6 вариант)
L = t_0;
T = t_K - t_0;
Kp_first_method = 1.2*T/L;   
Ti_first_method = 2*L;   
Td_first_method = 0.5*L;
fprintf('Метод 1: L = %.4f c, T = %.4f c\n', L, T);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', Kp_first_method, Ti_first_method, Td_first_method);

% 3. Оценка системы с ПИД регулятором
Kp = Kp_first_method;
Ti = Ti_first_method;
Td = Td_first_method;
C = pid(Kp, Kp/Ti, Kp*Td);
Sp = stepinfo(feedback(C*Go,1));
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
    Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
    Sp.Overshoot,    Sp.Overshoot <= sigma_req, ...
    dcgain(feedback(1,C*Go)));

% 4. Автоматическая настройка с помощью pidtune
Ca = pidtune(Go, 'PID');
Sa = stepinfo(feedback(Ca*Go, 1));
fprintf('Автоматическая настройка: Kp=%.4f Ki=%.4f Kd=%.4f | t_п=%.4f c, sigma=%.2f %%\n', ...
    Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, Sa.Overshoot);

% 5. Сравнение Зинглера-Николса и pidtune
t_sim = 0:0.01:30;
figure('Name','Сравнение ЗН и pidtune');
plot(t_sim, step(feedback(C*Go,1),   t_sim)); hold on;
plot(t_sim, step(feedback(Ca*Go, 1), t_sim));
legend('Зиглер-Николс', 'pidtune');
xlabel('t, с'); ylabel('y(t)'); grid on;
title('Переходные процессы: Зиглер-Николс и pidtune');

[Gm1, Pm1] = margin(C*Go);
[Gm2, Pm2] = margin(Ca*Go);
fprintf('Запас устойчивости, Зиглер-Николс: по амплитуде = %.2f дБ, по фазе = %.2f град\n', ...
    20*log10(Gm1), Pm1);
fprintf('Запас устойчивости, pidtune: по амплитуде = %.2f дБ, по фазе = %.2f град\n', ...
    20*log10(Gm2), Pm2);

