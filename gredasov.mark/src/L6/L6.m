clear; 
clc; 
close all;

s = tf('s');

G_0 = 1/(s + 1)^2;
sigma_req = 5;
t_p_req = 0.5;

%% 1. Оценка исходной замкнутой системы
G_closed_orig = feedback(G_0, 1);
S_orig = stepinfo(G_closed_orig);
[Gm_orig, Pm_orig, Wcg_orig, Wcp_orig] = margin(G_0);

fprintf('Оценка исходной замкнутой системы\n');
fprintf('Полюса: '); fprintf('%.3f  ', pole(G_closed_orig)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed_orig));
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n', ...
        S_orig.SettlingTime, S_orig.SettlingTime <= t_p_req, ...
        S_orig.Overshoot,    S_orig.Overshoot <= sigma_req, ...
        dcgain(feedback(1, G_0)));
fprintf('Запас по амплитуде: %.2f дБ\n', 20*log10(Gm_orig));
fprintf('Запас по фазе: %.2f град.\n\n', Pm_orig);

%% 2. Настройка ПИД методом Зиглера-Николса (первый метод)
L = 0.2817;
T = 2.7183;

Kp_zn = 1.2*T/L;   
Ti_zn = 2*L;   
Td_zn = 0.5*L;
fprintf('Настройка ПИД-регулятора методом Зиглера-Николса:\nL = %.4f c, T = %.4f c\n', L, T);
fprintf('Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', Kp_zn, Ti_zn, Td_zn);

%% 3. Оценка системы с ПИД регулятором Зиглера-Николса
C_zn = pid(Kp_zn, Kp_zn/Ti_zn, Kp_zn*Td_zn);
G_pid_zn = feedback(C_zn*G_0, 1);
S_zn = stepinfo(G_pid_zn);
[Gm_zn, Pm_zn, Wcg_zn, Wcp_zn] = margin(C_zn*G_0);

fprintf('Оценка системы с ПИД регулятором Зиглера-Николса\n');
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp_zn, Kp_zn/Ti_zn, Kp_zn*Td_zn);
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n', ...
        S_zn.SettlingTime, S_zn.SettlingTime <= t_p_req, ...
        S_zn.Overshoot,    S_zn.Overshoot <= sigma_req, ...
        dcgain(feedback(1,C_zn*G_0)));
fprintf('Запас по амплитуде: %.2f дБ\n', 20*log10(Gm_zn));
fprintf('Запас по фазе: %.2f град.\n\n', Pm_zn);

%% 4. График переходного процесса системы с ПИД-регулятором Зиглера-Николса
t = 0:0.001:10;
[y_zn, t] = step(G_pid_zn, t);

figure;
plot(t, y_zn, 'b', 'LineWidth', 1.5);
hold on; grid on;

yline(1, 'k--'); yline(1.05, 'r:'); yline(0.95, 'r:');

xline(t_p_req, 'g--', ...
    'LineWidth', 1, ...
    'LabelVerticalAlignment', 'bottom');

xline(S_zn.SettlingTime, 'm--', ...
    'LineWidth', 1, ...
    'LabelVerticalAlignment', 'bottom');

xlabel('Время, с'); ylabel('Выходная величина');
title('Переходный процесс замкнутой системы с ПИД-регулятором Зиглера–Николса');

legend('Переходная характеристика', 'Установившееся значение', ...
       'Верхняя граница 5%', 'Нижняя граница 5%', ...
       sprintf('Требуемое t_p = %.1f с', t_p_req), ...
       sprintf('Полученное t_p = %.4f с', S_zn.SettlingTime), ...
       'Location', 'best');
hold off;

%% 5. Автоматическая настройка с помощью pidtune
C_auto = pidtune(G_0, 'PID');
G_pid_auto = feedback(C_auto*G_0, 1);
S_auto = stepinfo(G_pid_auto);
[Gm_auto, Pm_auto, Wcg_auto, Wcp_auto] = margin(C_auto*G_0);

fprintf('Автоматическая настройка:\nKp = %.4f, Ki = %.4f, Kd = %.4f\n', ...
        C_auto.Kp, C_auto.Ki, C_auto.Kd);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', C_auto.Kp, C_auto.Ki, C_auto.Kd);
fprintf('t_п = %.4f c (Соблюдение требования: %d), sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n', ...
        S_auto.SettlingTime, S_auto.SettlingTime <= t_p_req, ...
        S_auto.Overshoot, S_auto.Overshoot <= sigma_req, ...
        dcgain(feedback(1, C_auto*G_0)));
fprintf('Запас по амплитуде: %.2f дБ\n', 20*log10(Gm_auto));
fprintf('Запас по фазе: %.2f град.\n\n', Pm_auto);

%% 6. Сравнение методов настройки ПИД-регулятора
figure;
step(G_pid_zn, G_pid_auto, 20);
hold on; grid on;

yline(1.05, 'r--'); yline(0.95, 'r--'); xline(0.5, 'k--');

title('Сравнение методов настройки ПИД-регулятора');
legend('Зиглер - Николс', 'Автоматическая настройка', ...
       'Верхняя граница 5%', 'Нижняя граница 5%', ...
       sprintf('Требуемое t_p = %.1f с', t_p_req), ...
       'Location','best');
xlabel('Время, с'); ylabel('Выходной сигнал');
hold off;
