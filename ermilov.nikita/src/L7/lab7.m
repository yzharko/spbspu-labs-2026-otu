clear;
clc;
close all;

n = 2;
A = [0, 2; -10, -2];
B = [1; 1];
C = [5, 0];
D = 0;
M = [0.5, 0; 6, 2];

t_sim = linspace(0, 10, 1001);
line_width = 1.5;

%% Замена базиса вектора состояния
det_M = det(M);
M_inv = inv(M);

A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

sys_orig = ss(A, B, C, D);
sys_new = ss(A_new, B_new, C_new, D);

%% Переxод к передаточной функции и проверка инвариантности
[num_orig, den_orig] = ss2tf(A, B, C, D);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, D);

W_sys = tf(num_orig, den_orig);
poles_sys = pole(W_sys);
y_steady = dcgain(W_sys);

%% Моделирование переходного процесса тремя способами
[y_orig, t_out] = step(sys_orig, t_sim);
[y_new, ~] = step(sys_new, t_sim);
[y_tf, ~] = step(W_sys, t_sim);

err_new = max(abs(y_orig - y_new));
err_tf = max(abs(y_orig - y_tf));

figure('Name', 'Переходные процессы трёх моделей', 'Color', 'w');
hold on;
grid on;
box on;

plot(t_out, y_orig, 'b-', 'LineWidth', line_width + 0.5, ...
    'DisplayName', 'Исходная модель (вход-состояние-выход)');
plot(t_out, y_new, 'r--', 'LineWidth', line_width, ...
    'DisplayName', 'Модель в новом базисе');
plot(t_out, y_tf, 'g:', 'LineWidth', line_width + 0.5, ...
    'DisplayName', 'Передаточная функция W(s)');
yline(y_steady, 'k:', 'DisplayName', 'Установившееся значение');

xlabel('Время t, с');
ylabel('y(t)');
title('Сравнение переходных характеристик трёх представлений системы');
legend('show', 'Location', 'best');
hold off;

%% Проверка управляемости и наблюдаемости по критерию Калмана
U = ctrb(A, B);
N = obsv(A, C);

rank_U = rank(U);
rank_N = rank(N);
det_U = det(U);
det_N = det(N);

%% Построение канонических форм и сравнение их откликов
a1 = den_orig(2);
a0 = den_orig(3);
b1 = num_orig(2);
b0 = num_orig(3);

A_ctrl = [0, 1; -a0, -a1];
B_ctrl = [0; 1];
C_ctrl = [b0, b1];
sys_ctrl = ss(A_ctrl, B_ctrl, C_ctrl, D);

A_obsv = A_ctrl.';
B_obsv = C_ctrl.';
C_obsv = B_ctrl.';
sys_obsv = ss(A_obsv, B_obsv, C_obsv, D);

[num_ctrl, den_ctrl] = ss2tf(A_ctrl, B_ctrl, C_ctrl, D);
[num_obsv, den_obsv] = ss2tf(A_obsv, B_obsv, C_obsv, D);

[y_ctrl, ~] = step(sys_ctrl, t_sim);
[y_obsv, ~] = step(sys_obsv, t_sim);

err_ctrl = max(abs(y_orig - y_ctrl));
err_obsv = max(abs(y_orig - y_obsv));

figure('Name', 'Переходные процессы канонических форм', 'Color', 'w');
hold on;
grid on;
box on;

plot(t_out, y_orig, 'b-', 'LineWidth', line_width + 0.5, ...
    'DisplayName', 'Исходная модель');
plot(t_out, y_ctrl, 'r--', 'LineWidth', line_width, ...
    'DisplayName', 'Каноническая управляемая форма');
plot(t_out, y_obsv, 'g:', 'LineWidth', line_width + 0.5, ...
    'DisplayName', 'Каноническая наблюдаемая форма');
yline(y_steady, 'k:', 'DisplayName', 'Установившееся значение');

xlabel('Время t, с');
ylabel('y(t)');
title('Сравнение переходных характеристик исходной и канонических моделей');
legend('show', 'Location', 'best');
hold off;

%% Вывод сводных результатов
fprintf('Замена базиса (det(M) = %.4f)\n', det_M);
fprintf('  A_new = [%.4f, %.4f; %.4f, %.4f]\n', ...
    A_new(1, 1), A_new(1, 2), A_new(2, 1), A_new(2, 2));
fprintf('  B_new = [%.4f; %.4f]\n', B_new(1), B_new(2));
fprintf('  C_new = [%.4f, %.4f]\n\n', C_new(1), C_new(2));

fprintf('Передаточная функция W(s)\n');
fprintf('  Исходный базис: num = [%.4f, %.4f, %.4f], den = [%.4f, %.4f, %.4f]\n', ...
    num_orig, den_orig);
fprintf('  Новый базис:    num = [%.4f, %.4f, %.4f], den = [%.4f, %.4f, %.4f]\n', ...
    num_new, den_new);
fprintf('  Установившееся значение W(0) = %.4f\n', y_steady);
fprintf('  Полюса системы:\n');
for k = 1:numel(poles_sys)
    fprintf('    s%d = % .4f %+.4fj\n', k, real(poles_sys(k)), imag(poles_sys(k)));
end

fprintf('\nКритерий Калмана\n');
fprintf('  U = [%.4f, %.4f; %.4f, %.4f], det(U) = %.4f, rank(U) = %d\n', ...
    U(1, 1), U(1, 2), U(2, 1), U(2, 2), det_U, rank_U);
fprintf('  N = [%.4f, %.4f; %.4f, %.4f], det(N) = %.4f, rank(N) = %d\n', ...
    N(1, 1), N(1, 2), N(2, 1), N(2, 2), det_N, rank_N);
fprintf('  Полная управляемость: %d, полная наблюдаемость: %d\n\n', ...
    rank_U == n, rank_N == n);

fprintf('Канонические формы\n');
fprintf('  Управляемая:  A_ctrl = [%.4f, %.4f; %.4f, %.4f], B_ctrl = [%.4f; %.4f], C_ctrl = [%.4f, %.4f]\n', ...
    A_ctrl(1, 1), A_ctrl(1, 2), A_ctrl(2, 1), A_ctrl(2, 2), B_ctrl(1), B_ctrl(2), C_ctrl(1), C_ctrl(2));
fprintf('  Наблюдаемая:  A_obsv = [%.4f, %.4f; %.4f, %.4f], B_obsv = [%.4f; %.4f], C_obsv = [%.4f, %.4f]\n', ...
    A_obsv(1, 1), A_obsv(1, 2), A_obsv(2, 1), A_obsv(2, 2), B_obsv(1), B_obsv(2), C_obsv(1), C_obsv(2));
fprintf('  Проверка ss2tf (управл.): num = [%.4f, %.4f, %.4f], den = [%.4f, %.4f, %.4f]\n', ...
    num_ctrl, den_ctrl);
fprintf('  Проверка ss2tf (наблюд.): num = [%.4f, %.4f, %.4f], den = [%.4f, %.4f, %.4f]\n\n', ...
    num_obsv, den_obsv);

fprintf('Максимальные абсолютные отклонения от исходной модели\n');
fprintf('  Новый базис:                  %.3e\n', err_new);
fprintf('  Передаточная функция W(s):    %.3e\n', err_tf);
fprintf('  Каноническая управляемая:     %.3e\n', err_ctrl);
fprintf('  Каноническая наблюдаемая:     %.3e\n', err_obsv);
