clear; clc; close all;

s = tf('s');
Go = 1/(s*(s+1)*(s+8));

sigma_req = 5;   
t_p_req   = 1.5;  

G_closed = feedback(Go, 1);
S1 = stepinfo(G_closed);

fprintf('Полюса замкнутой системы:\n'); disp(pole(G_closed));
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('e_уст = %.6f\n', dcgain(feedback(1, Go)));
fprintf('t_п = %.4f с (требуемое %.2f)\n', S1.SettlingTime, t_p_req);
fprintf('sigma = %.2f %% (требуемое %.4f)\n', S1.Overshoot, sigma_req);

%% 3.2. Настройка методом Зиглера-Николса (2-й метод)
[Kcr, ~, Wcg, ~] = margin(Go);         
Tcr = 2*pi/Wcg;

Kp_second_method = 0.6  * Kcr;
Ti_second_method = 0.5  * Tcr;
Td_second_method = 0.125* Tcr;

fprintf('\nКритические параметры объекта:\n');
fprintf('  K_кр  = %.4f\n', Kcr);
fprintf('  w_кр  = %.4f рад/с\n', Wcg);
fprintf('  T_кр  = %.4f с\n\n', Tcr);

fprintf('Параметры ПИД (2-й метод Зиглера-Николса):\n');
fprintf('  Kp = %.4f\n', Kp_second_method);
fprintf('  Ti = %.4f с\n', Ti_second_method);
fprintf('  Td = %.4f с\n', Td_second_method);
fprintf('  Ki = Kp/Ti = %.4f\n', Kp_second_method/Ti_second_method);
fprintf('  Kd = Kp*Td = %.4f\n', Kp_second_method*Td_second_method);

%% Зиглер-Николс
C = pid(Kp_second_method, Kp_second_method/Ti_second_method, Kp_second_method*Td_second_method);
W_closed_PID = feedback(C * Go, 1);
S_PID = stepinfo(W_closed_PID);

fprintf('Передаточная функция ПИД-регулятора:\n');
disp(C);

fprintf('Показатели качества с ПИД (Зиглер-Николс):\n');
fprintf('  e_уст = %.4f\n', dcgain(feedback(1, C*Go)));
fprintf('  t_п = %.4f с (требование <= %.2f)  -> %d\n', ...
        S_PID.SettlingTime, t_p_req, S_PID.SettlingTime <= t_p_req);
fprintf('  sigma = %.2f %% (требование <= %.2f) -> %d\n', ...
        S_PID.Overshoot, sigma_req, S_PID.Overshoot <= sigma_req);

%% pidtune
Ca = pidtune(Go, 'PID');
W_closed_auto = feedback(Ca * Go, 1);
Sa = stepinfo(W_closed_auto);

fprintf('\nПараметры ПИД (автонастройка pidtune):\n');
fprintf('  Kp = %.4f\n', Ca.Kp);
fprintf('  Ki = %.4f\n', Ca.Ki);
fprintf('  Kd = %.4f\n', Ca.Kd);
fprintf('  Ti = %.4f с\n', Ca.Kp/Ca.Ki);
fprintf('  Td = %.4f с\n', Ca.Kd/Ca.Kp);
fprintf('\nПоказатели качества (автонастройка):\n');
fprintf('  e_уст = %.4f\n', dcgain(feedback(1, Ca*Go)));
fprintf('  t_п = %.4f с (требование <= %.2f)  -> %d\n', ...
        Sa.SettlingTime, t_p_req, Sa.SettlingTime <= t_p_req);
fprintf('  sigma = %.2f %% (требование <= %.2f) -> %d\n', ...
        Sa.Overshoot, sigma_req, Sa.Overshoot <= sigma_req);

fprintf('Передаточная функция ПИД-регулятора (pidtune):\n');
Ca

figure;
step(W_closed_PID, 'b', W_closed_auto, 'r', 15); % синий - ЗН, красный - авто
grid on;
legend('Зиглер-Николс', 'Автонастройка pidtune', 'Location', 'best');
title('Сравнение переходных процессов: Зиглер-Николс vs pidtune');
xlabel('t, с'); ylabel('Amplitude');

% сравнить показатели
[Gm_ZN, Pm_ZN, Wcg_ZN, Wcp_ZN] = margin(C * Go);
[Gm_A,  Pm_A,  Wcg_A,  Wcp_A]  = margin(Ca * Go);

fprintf('Запасы устойчивости (Зиглер-Николс):\n');
fprintf('  По амплитуде: %.2f дБ\n', 20*log10(Gm_ZN));
fprintf('  По фазе: %.2f град\n\n', Pm_ZN);

fprintf('Запасы устойчивости (pidtune):\n');
fprintf('  По амплитуде: %.2f дБ\n', 20*log10(Gm_A));
fprintf('  По фазе: %.2f град\n\n', Pm_A);

