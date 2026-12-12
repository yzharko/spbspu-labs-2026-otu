clear; clc; close all;

% G(s) = 2 / (s + 0.2)(s + 0.8) = 2 / (s^2 + s + 0.16)
% Требования: tп <= 5.0 с, sigma <= 8 %
tp_req = 5.0;
sigma_req = 8;

%% Исследование исходной САУ
num = 2;
den = [1  1  0.16];
G_open = tf(num, den);
G_closed = feedback(G_open, 1);

% Проверка устойчивости
char_eq = den + [zeros(1, numel(den)-1) num];
fprintf('Характеристический полином замкнутой системы:\n'); disp(char_eq);
fprintf('Корни:\n'); disp(roots(char_eq));
fprintf('Устойчивость: %d\n', isstable(G_closed));

% Исходные показатели
S = stepinfo(G_closed);
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    S.SettlingTime, S.Overshoot, dcgain(feedback(1,G_open)));

%% Настройка ПИД методом Зиглера-Николса (метод 1)
t = 0:0.001:40;
y = step(G_open, t);
K = dcgain(G_open);
dy = gradient(y, t);
[k_max, i] = max(dy); % точка перегиба = максимум скорости роста
L = t(i) - y(i)/k_max;
T = K / k_max;

Kp = 1.2*T/L;
Ti = 2*L;
Td = 0.5*L;
fprintf('Метод 1: K = %.4f, L = %.4f c, T = %.4f c\n', K, L, T);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', Kp, Ti, Td);

%% Оценка системы с ПИД регулятором
C  = pid(Kp, Kp/Ti, Kp*Td);
Wc = feedback(C*G_open, 1);
Sp = stepinfo(Wc);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
    Sp.SettlingTime, Sp.SettlingTime <= tp_req, ...
    Sp.Overshoot,    Sp.Overshoot <= sigma_req, ...
    dcgain(feedback(1, C*G_open)));

figure('Name', 'Исходная кривая разгона и касательная');
plot(t, y); hold on; grid on;
plot(t, k_max*(t - L), 'r--');
plot(t, K*ones(size(t)), 'k--');
xlim([0 15]); ylim([0 1.2*K]);
xlabel('t, c'); ylabel('y(t)');
legend('Переходная характеристика объекта', 'Касательная в точке перегиба', 'K', 'Location', 'southeast');
title(sprintf('Метод Зиглера-Николса: L = %.3f c, T = %.3f c', L, T));

%% Автоматическая настройка ПИД
Ca = pidtune(G_open, 'PID');
Wa = feedback(Ca*G_open, 1);
Sa = stepinfo(Wa);
fprintf('Автоматическая настройка: Kp=%.4f Ki=%.4f Kd=%.4f | t_п=%.4f c, sigma=%.2f %%\n', ...
    Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, Sa.Overshoot);

figure('Name', 'Переходные процессы замкнутой системы');
step(G_closed, Wc, Wa, 30); grid on; hold on;
yline(1 + sigma_req/100, 'r--');
xlabel('t, c'); ylabel('y(t)');
legend('Без регулятора', 'С ПИД-регулятором (Зиглер-Николс)', 'С ПИД-регулятором (pidtune)', ...
    'Допустимое перерегулирование', 'Location', 'best');
title('Переходные характеристики замкнутой системы');
