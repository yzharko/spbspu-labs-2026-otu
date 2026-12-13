clear; 
clc; 
close all;

s = tf('s');
Go = 1/((s + 0.1)^2*(s + 1));
sigma_req = 5;
t_p_req = 15;

%% 1. Оценка исходной ЗАМКНУТОЙ системы
G_closed = feedback(Go,1);
S = stepinfo(G_closed);
fprintf('Полюса: '); fprintf('%.3f  ', pole(G_closed)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
        S.SettlingTime, S.Overshoot, dcgain(feedback(1,Go)));

figure;
step(G_closed, 40);
grid on;
title('Переходная характеристика исходной замкнутой системы');
xlabel('Время, с');
ylabel('Амплитуда');

%% 2. Настройка ПИД методом Зиглера-Николса
% Метод 2
% Экспериментальный подбор критического коэффициента
Ti = Inf;
Td = 0;

Kp_values = [0.22 0.24 0.241 0.242 0.243 0.244 0.245 0.25 0.3];

figure;
for i = 1:length(Kp_values)
    Kp = Kp_values(i);
    C = pid(Kp, Kp/Ti, Kp*Td);
    G_exp = feedback(C*Go,1);

    subplot(3,3,i);
    step(G_exp, 150);
    grid on;
    title(sprintf('K_p = %.3f', Kp));
    xlabel('Время, с');
    ylabel('Амплитуда');
end
sgtitle('Экспериментальный подбор критического коэффициента');

% Проверка экспериментальных результатов частотным методом
[Kcr, ~, Wcg, ~] = margin(Go);
Tcr = 2*pi/Wcg;

% Расчет параметров ПИД-регулятора по методу Зиглера-Николса
Kp = 0.6*Kcr;  
Ti = 0.5*Tcr;
Td = 0.125*Tcr;
fprintf('Метод 2: K_кр = %.4f, T_кр = %.4f c\n', Kcr, Tcr);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n', Kp, Ti, Td);

%% 3. Оценка системы с ПИД-регулятором
C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go,1);
Sp = stepinfo(G_pid);

fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('Полюса: '); fprintf('%.3f  ', pole(G_pid)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_pid));
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
        Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
        Sp.Overshoot,    Sp.Overshoot <= sigma_req, ...
        dcgain(feedback(1,C*Go)));

figure;
step(G_pid, 80);
grid on;
title('Переходная характеристика системы с ПИД-регулятором');
xlabel('Время, с');
ylabel('Амплитуда');

%% 4. Дополнительная ручная настройка ПИД-регулятора
Kp_new = 0.1;
Ti_new = 20;
Td_new = 5;

C_new = pid(Kp_new, Kp_new/Ti_new, Kp_new*Td_new);
G_new = feedback(C_new*Go,1);
Sn = stepinfo(G_new);

fprintf('\nДополнительная настройка:\n');
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp_new, Kp_new/Ti_new, Kp_new*Td_new);
fprintf('Полюса: '); fprintf('%.3f  ', pole(G_new)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_new));
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n', ...
        Sn.SettlingTime, Sn.SettlingTime <= t_p_req, ...
        Sn.Overshoot,    Sn.Overshoot <= sigma_req, ...
        dcgain(feedback(1,C_new*Go)));

figure;
step(G_pid, G_new, 80);
grid on;
title('Сравнение переходных характеристик');
xlabel('Время, с');
ylabel('Амплитуда');
legend('Метод Зиглера-Николса', 'Ручная настройка');
