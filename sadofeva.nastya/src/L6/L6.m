clear;
clc;
close all;

s = tf('s');
Go = 1/(s + 1)^2;
sigma_req = 5;
t_p_req = 0.5;

G_closed = feedback(Go, 1);
S = stepinfo(G_closed);
fprintf('Исходная замкнутая система\n');
fprintf('Полюса:\n');
disp(pole(G_closed));
fprintf('Устойчива (1 — да, 0 — нет): %d\n', isstable(G_closed));
fprintf('t_п = %.4f с, sigma = %.2f %%, ошибка = %.4f\n\n', ...
        S.SettlingTime, S.Overshoot, dcgain(feedback(1, Go)));

t = 0:0.001:10;
y = step(Go, t);
y_final = dcgain(Go);

[slope, idx] = max(gradient(y, t));
L = t(idx) - y(idx)/slope;
t_at_final = t(idx) + (y_final - y(idx))/slope;
T = t_at_final - L;

Kp = 1.2*T/L;
Ti = 2*L;
Td = 0.5*L;
fprintf('Метод 1: L = %.4f с, T = %.4f с\n', L, T);
fprintf('Kp = %.4f, Ti = %.4f с, Td = %.4f с\n\n', Kp, Ti, Td);

C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go, 1);
Sp = stepinfo(G_pid);
fprintf('Система с ПИД-регулятором\n');
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('Устойчива (1 — да, 0 — нет): %d\n', isstable(G_pid));
fprintf('t_п = %.4f с, предел %.2f с, соблюдён (1/0): %d\n', ...
        Sp.SettlingTime, t_p_req, Sp.SettlingTime <= t_p_req);
fprintf('sigma = %.2f %%, предел %.2f %%, соблюдён (1/0): %d\n', ...
        Sp.Overshoot, sigma_req, Sp.Overshoot <= sigma_req);
fprintf('Установившаяся ошибка = %.4f\n', dcgain(feedback(1, C*Go)));

figure;
step(G_pid);
grid on;
title('Переходный процесс замкнутой системы с ПИД-регулятором');
