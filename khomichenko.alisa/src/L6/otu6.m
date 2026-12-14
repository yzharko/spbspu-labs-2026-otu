clear;
clc;
close all;

Go = tf(2, [1 1 0.16]);
sigma_req = 8;
t_p_req = 5;

%% 1. Оценка исходной ЗАМКНУТОЙ системы
G_closed = feedback(Go, 1);
S = stepinfo(G_closed);

fprintf('Полюса исходной замкнутой системы:\n');
disp(pole(G_closed));
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f с, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    S.SettlingTime, S.Overshoot, dcgain(feedback(1, Go)));

%% 2. Настройка ПИД методом Зиглера-Николса
% Метод 1: по кривой разгона объекта
t = (0:0.001:30)';
y = step(Go, t);
K = dcgain(Go);

dy = gradient(y, t);
[slope, idx] = max(dy);
t0 = t(idx);
y0 = y(idx);

L = t0 - y0/slope;
T = K/slope;

Kp_first_method = 1.2*T/(K*L);
Ti_first_method = 2*L;
Td_first_method = 0.5*L;

fprintf('Метод 1: L = %.4f с, T = %.4f с\n', L, T);
fprintf('         Kp = %.4f, Ti = %.4f с, Td = %.4f с\n\n', ...
    Kp_first_method, Ti_first_method, Td_first_method);

figure;
plot(t, y, 'LineWidth', 1.5);
hold on;
plot([L L+T], [0 K], '--', 'LineWidth', 1.5);
plot(t0, y0, 'o');
grid on;
xlabel('Время, с');
ylabel('Выход объекта');
title('Определение L и T по кривой разгона');
legend('Кривая разгона', 'Касательная', 'Точка перегиба', ...
    'Location', 'best');

%% 3. Оценка системы с ПИД-регулятором
Kp = Kp_first_method;
Ti = Ti_first_method;
Td = Td_first_method;

C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go, 1);
Sp = stepinfo(G_pid);

fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('Полюса замкнутой системы с ПИД-регулятором:\n');
disp(pole(G_pid));
fprintf('Устойчивость: %d\n', isstable(G_pid));

fprintf('t_п = %.4f с (соблюдение требования: %d)\n', ...
    Sp.SettlingTime, Sp.SettlingTime <= t_p_req);
fprintf('sigma = %.2f %% (соблюдение требования: %d)\n', ...
    Sp.Overshoot, Sp.Overshoot <= sigma_req);
fprintf('Установившаяся ошибка = %.4f\n', ...
    dcgain(feedback(1, C*Go)));

figure;
step(G_closed, G_pid, 0:0.01:15);
grid on;
title('Переходные процессы замкнутой системы');
legend('Без регулятора', 'С ПИД-регулятором', 'Location', 'best');

