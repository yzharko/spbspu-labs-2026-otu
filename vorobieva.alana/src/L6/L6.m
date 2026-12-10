clear; clc; close all;

Go = tf(2, conv([1 0.2], [1 0.8]));
sigma_req = 8;
t_p_req   = 5.0;

G_closed = feedback(Go, 1);
S = stepinfo(G_closed);
p = pole(G_closed);
fprintf('Полюса: '); fprintf('%.3f%+.3fj  ', [real(p) imag(p)].'); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n\n', ...
  S.SettlingTime, S.Overshoot, dcgain(feedback(1, Go)));

figure; step(G_closed); grid on;
title('Исходная замкнутая система');

t = (0:0.001:35)';
[y, t] = step(Go, t);
dy = gradient(y, t);
[slope, i] = max(dy);
K0 = dcgain(Go);
L = t(i) - y(i)/slope;
T = K0/slope;

Kp_first_method = 1.2*T/L;
Ti_first_method = 2*L;
Td_first_method = 0.5*L;
fprintf('Метод 1: L = %.4f c, T = %.4f c\n', L, T);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', ...
  Kp_first_method, Ti_first_method, Td_first_method);

figure;
plot(t, y, 'b', 'LineWidth', 1.5); hold on;
plot([L L+T], [0 K0], 'r--', 'LineWidth', 1.5);
plot(t(i), y(i), 'ko', 'MarkerFaceColor', 'k');
yline(K0, 'k:'); grid on; xlim([0 25]);
xlabel('Время, с'); ylabel('y(t)');
legend('Кривая разгона', 'Касательная', 'Точка перегиба', 'K_0', ...
  'Location', 'southeast');
title(sprintf('Кривая разгона: L = %.3f c, T = %.3f c', L, T));

Kp = Kp_first_method; Ti = Ti_first_method; Td = Td_first_method;
C = pid(Kp, Kp/Ti, Kp*Td);
G_pid = feedback(C*Go, 1);
Sp = stepinfo(G_pid);
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Kp/Ti, Kp*Td);
fprintf(['t_п = %.4f c (Соблюдение требования: %d), ' ...
  'sigma = %.2f %% (Соблюдение требования: %d), ошибка = %.4f\n\n'], ...
  Sp.SettlingTime, Sp.SettlingTime <= t_p_req, ...
  Sp.Overshoot,    Sp.Overshoot    <= sigma_req, ...
  dcgain(feedback(1, C*Go)));

Ca = pidtune(Go, 'PID');
G_auto = feedback(Ca*Go, 1);
Sa = stepinfo(G_auto);
fprintf('Автоматическая настройка: Kp=%.4f Ki=%.4f Kd=%.4f | t_п=%.4f c, sigma=%.2f %%\n', ...
  Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, Sa.Overshoot);
fprintf('Требования: t_п <= %.1f c: %d, sigma <= %.0f %%: %d\n', ...
  t_p_req, Sa.SettlingTime <= t_p_req, sigma_req, Sa.Overshoot <= sigma_req);

figure;
step(G_closed, 'k--', G_pid, 'b-', G_auto, 'g-', 15); grid on;
yline(1 + sigma_req/100, 'r:');
legend('Без регулятора', 'ПИД (Зиглер-Николс)', 'ПИД (pidtune)', ...
  'Допустимое \sigma', 'Location', 'best');
title('Переходные процессы: вариант 6');

drawnow;
figs = findall(0, 'Type', 'figure');
for i = 1:numel(figs)
    exportgraphics(figs(i), sprintf('lab6_fig_%d.png', figs(i).Number), 'Resolution', 300);
end
