clear;
clc;
close all;

s = tf('s');
Go = 1/((s + 0.2)^2*(s + 4));
sigma_req = 8;
t_p_req = 5;

%% 1. Оценка исходной замкнутой системы
G_closed = feedback(Go,1);
S = stepinfo(G_closed);
fprintf('Полюса:\n');
disp(pole(G_closed));
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f с, sigma = %.2f %%, ошибка = %.4f\n\n', S.SettlingTime, S.Overshoot, dcgain(feedback(1,Go)));

%% 2. Настройка ПИД методом Зиглера — Николса
% Метод 2
[Kcr, ~, Wcg] = margin(Go);
Tcr = 2*pi/Wcg;
Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;
fprintf('Метод 2: K_кр = %.4f, T_кр = %.4f с\n', Kcr, Tcr);
fprintf('         Kp = %.4f, Ti = %.4f с, Td = %.4f с\n\n', Kp, Ti, Td);

%% 3. Оценка системы с ПИД-регулятором
C = pid(Kp, Kp/Ti, Kp*Td);
Gp = feedback(C*Go,1);
Sp = stepinfo(Gp);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('Устойчивость: %d\n', isstable(Gp));
fprintf('t_п = %.4f с (соблюдение требования: %d), sigma = %.2f %% (соблюдение требования: %d), ошибка = %.4f\n\n', Sp.SettlingTime, Sp.SettlingTime <= t_p_req, Sp.Overshoot, Sp.Overshoot <= sigma_req, dcgain(feedback(1,C*Go)));

%% 4. Автоматическая настройка с помощью pidtune
Ca = pidtune(Go,'PID');
Ga = feedback(Ca*Go,1);
Sa = stepinfo(Ga);
fprintf('Автонастройка: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('t_п = %.4f с (соблюдение требования: %d), sigma = %.2f %% (соблюдение требования: %d)\n\n', Sa.SettlingTime, Sa.SettlingTime <= t_p_req, Sa.Overshoot, Sa.Overshoot <= sigma_req);

[Gm, Pm] = margin(C*Go);
[Gma, Pma] = margin(Ca*Go);
fprintf('Зиглер — Николс: запас по усилению = %.2f дБ, по фазе = %.2f град.\n', 20*log10(Gm), Pm);
fprintf('Автонастройка:   запас по усилению = %.2f дБ, по фазе = %.2f град.\n', 20*log10(Gma), Pma);

figure;
step(Gp,Ga);
grid on;
legend('Зиглер — Николс','Автонастройка');
title('Переходные процессы замкнутой системы с ПИД-регулятором');
