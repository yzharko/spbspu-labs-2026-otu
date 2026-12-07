clear;
clc;
close all;

%% 1. Исходные данные
n = 2;
A = [-2, 4; 0.5, -4];
B = [1; 1];
CT = [1; 0];
C = CT.';
D = 0;
M = [2, 1; 0, 4];

%% 2. Замена базиса: x = M*x_new
A_new = M \ (A*M);
B_new = M \ B;
C_new = C*M;
disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

%% 3. Передаточная функция
num_expected = [0, 1, 8];
den_expected = [1, 6, 6];
[num, den] = ss2tf(A, B, C, D);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, D);
tol = 1e-9;
assert(norm(num - num_expected, inf) < tol && ...
    norm(den - den_expected, inf) < tol, ...
    'Коэффициенты ss2tf расходятся с аналитическим расчётом.');
assert(norm(num_new - num, inf) < tol && norm(den_new - den, inf) < tol, ...
    'Коэффициенты передаточных функций расходятся.');
W_tf = tf(num_expected, den_expected);
disp('W(s) ='); disp(W_tf);
disp('Передаточные функции совпадают.');

%% 4. Переходные процессы при единичной ступени и x(0) = 0
t = (0:0.01:10).';
y_old = step(ss(A, B, C, D), t);
y_new = step(ss(A_new, B_new, C_new, D), t);
y_tf = step(W_tf, t);
fprintf('max |y_old - y_new| = %.3e\n', norm(y_old-y_new, inf));
fprintf('max |y_old - y_tf|  = %.3e\n', norm(y_old-y_tf, inf));
fprintf('Установившееся значение y = %.6f\n', dcgain(W_tf));

figure('Name', 'Переходные процессы', 'Color', 'w');
plot(t, y_old, 'r-', 'LineWidth', 2); hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on;
xlabel('t, s'); ylabel('y(t)');
title('Реакция на единичную ступень');
legend('Исходная модель', 'Новый базис', 'Передаточная функция', ...
    'Location', 'southeast');

%% 5. Управляемость и наблюдаемость
U = ctrb(A, B);
N = obsv(A, C);
disp('U ='); disp(U);
disp('N ='); disp(N);
fprintf('rank(U) = %d, rank(N) = %d, n = %d\n', rank(U), rank(N), n);

%% 6. Канонические формы и сравнение переходных процессов
A_c = [0, 1; -6, -6];
B_c = [0; 1];
C_c = [8, 1];

A_o = A_c.';
B_o = C_c.';
C_o = B_c.';

y_c = step(ss(A_c, B_c, C_c, D), t);
y_o = step(ss(A_o, B_o, C_o, D), t);
fprintf('max |y_old - y_c| = %.3e\n', norm(y_old-y_c, inf));
fprintf('max |y_old - y_o| = %.3e\n', norm(y_old-y_o, inf));

figure('Name', 'Канонические формы', 'Color', 'w');
plot(t, y_old, 'r-', 'LineWidth', 2); hold on;
plot(t, y_c, 'b--', 'LineWidth', 1.5);
plot(t, y_o, 'g:', 'LineWidth', 2);
grid on;
xlabel('t, s'); ylabel('y(t)');
title('Сравнение канонических и исходной моделей');
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', ...
    'Location', 'southeast');
