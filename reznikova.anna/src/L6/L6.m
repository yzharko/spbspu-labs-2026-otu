clear;
clc;
close all;

Go = tf(2, conv([1 0.2], [1 0.8]));
sigma_req = 8;
t_p_req = 5;

%% 1. Оценка исходной замкнутой системы
G_closed = feedback(Go, 1);
S = stepinfo(G_closed);
disp('Полюса исходной замкнутой системы:');
disp(pole(G_closed));
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f с, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    S.SettlingTime, S.Overshoot, dcgain(feedback(1, Go)));

figure('Name', 'Исходная замкнутая система');
step(G_closed);
grid on;
title('Переходный процесс до установки ПИД-регулятора');

%% 2. Первый метод Зиглера – Николса
t = (0:0.01:35)';
[y, t] = step(Go, t);
dy = gradient(y, t);
[slope, i] = max(dy);
K_object = dcgain(Go);
L = t(i) - y(i)/slope;
T = K_object/slope;

figure('Name', 'Кривая разгона объекта');
plot(t, y, 'b', 'LineWidth', 1.5);
hold on;
plot([L L+T], [0 K_object], 'r--', 'LineWidth', 1.5);
plot(t(i), y(i), 'ko', 'MarkerFaceColor', 'k');
yline(K_object, 'k:');
grid on;
xlim([0 25]);
xlabel('Время, с');
ylabel('y(t)');
title('Кривая разгона и касательная в точке перегиба');
legend('Кривая разгона', 'Касательная', 'Точка перегиба', 'Установившийся уровень', ...
    'Location', 'southeast');

Kp = 1.2*T/L;
Ti = 2*L;
Td = 0.5*L;
fprintf('Метод 1: L = %.4f с, T = %.4f с\n', L, T);
fprintf('Kp = %.4f, Ti = %.4f с, Td = %.4f с\n', Kp, Ti, Td);

%% 3. Оценка системы с ПИД-регулятором
C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go, 1);
Sp = stepinfo(G_pid);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf('t_п = %.4f с (до %.1f с, соблюдено: %d), sigma = %.2f %% (до %.0f %%, соблюдено: %d), ошибка = %.4f\n\n', ...
    Sp.SettlingTime, t_p_req, Sp.SettlingTime <= t_p_req, ...
    Sp.Overshoot, sigma_req, Sp.Overshoot <= sigma_req, dcgain(feedback(1, C*Go)));

%% 4. Задание со звёздочкой — автонастройка и сравнение
Ca = pidtune(Go, 'PID');
G_auto = feedback(Ca*Go, 1);
Sa = stepinfo(G_auto);
fprintf('Автонастройка: Kp = %.4f, Ki = %.4f, Kd = %.4f\n', Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('t_п = %.4f с (до %.1f с, соблюдено: %d), sigma = %.2f %% (до %.0f %%, соблюдено: %d)\n', ...
    Sa.SettlingTime, t_p_req, Sa.SettlingTime <= t_p_req, ...
    Sa.Overshoot, sigma_req, Sa.Overshoot <= sigma_req);

[Gm_pid, Pm_pid] = margin(C*Go);
[Gm_auto, Pm_auto] = margin(Ca*Go);
fprintf('Зиглер – Николс: запас по амплитуде %.2f дБ, по фазе %.2f град\n', ...
    20*log10(Gm_pid), Pm_pid);
fprintf('pidtune: запас по амплитуде %.2f дБ, по фазе %.2f град\n', ...
    20*log10(Gm_auto), Pm_auto);
fprintf('Устойчивость замкнутых систем (1 = да): Зиглер – Николс %d, pidtune %d\n', ...
    isstable(G_pid), isstable(G_auto));

figure('Name', 'Сравнение настроек ПИД');
step(G_pid, G_auto);
grid on;
legend('Зиглер – Николс', 'Автонастройка (pidtune)', 'Location', 'best');
title('Переходные процессы при двух настройках ПИД');
