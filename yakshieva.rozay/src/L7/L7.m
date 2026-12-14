clear;
clc;
close all;

n = 2;
A = [1, 1;
     -15, -2];
B = [0; 1];
CT = [10; 1];
C = CT';
M = [2, 8;
     0, 2];

A_new = M \ (A * M)
B_new = M \ B
C_new = C * M

syms s;
sI_A = s*eye(n) - A;
W_sym = simplifyFraction(C * (sI_A \ B));
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num_sym, den_sym] = numden(W_sym);
den_analytic = sym2poly(den_sym);
num_analytic = [0, sym2poly(num_sym)] / den_analytic(1);
den_analytic = den_analytic / den_analytic(1);
W_tf = tf(num_analytic, den_analytic);

[num, den] = ss2tf(A, B, C, 0);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
disp('W(s) по исходной модели'); disp(tf(num, den));
disp('W(s) по модели в новом базисе'); disp(tf(num_new, den_new));

tol = 1e-9;
assert(all(abs(num - num_analytic) < tol) && ...
       all(abs(den - den_analytic) < tol), ...
       'Передаточная функция исходной модели не совпала с аналитической.');
assert(all(abs(num_new - num_analytic) < tol) && ...
       all(abs(den_new - den_analytic) < tol), ...
       'Передаточная функция в новом базисе не совпала с аналитической.');
fprintf('Все три передаточные функции совпадают.\n');

t = (0:0.02:12)';
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

y_old = step(sys_old, t);
y_new = step(sys_new, t);
y_tf = step(W_tf, t);

figure('Name', 'Сравнение переходных характеристик');
plot(t, y_old, '-', 'Color', [0.30 0.75 1.00], 'LineWidth', 2.5);
hold on;
plot(t, y_new, '--', 'Color', [1.00 0.85 0.25], 'LineWidth', 1.5);
plot(t, y_tf, 'o', 'Color', [1.00 0.45 0.72], ...
    'MarkerIndices', 1:30:numel(t), 'MarkerSize', 7, 'LineWidth', 1.5);
hold off;
grid on;
xlabel('Время, с');
ylabel('Выход y(t)');
legend('Исходная модель', 'Новый базис', 'Передаточная функция', ...
    'Location', 'best');

fprintf('Максимальное отклонение нового базиса: %.3e\n', max(abs(y_old - y_new)));
fprintf('Максимальное отклонение передаточной функции: %.3e\n', max(abs(y_old - y_tf)));

U = ctrb(A, B);
N = obsv(A, C);
rank_U = rank(U);
rank_N = rank(N);

fprintf('\nМатрица управляемости U\n'); disp(U);
fprintf('rank(U) = %d при n = %d\n', rank_U, n);
fprintf('Матрица наблюдаемости N\n'); disp(N);
fprintf('rank(N) = %d при n = %d\n', rank_N, n);
assert(rank_U == n && rank_N == n, ...
    'Для перехода к каноническим формам необходимы полные ранги.');
fprintf('Система полностью управляема и наблюдаема.\n');

Ac = U \ (A * U)
Bc = U \ B
Cc = C * U

Ao = (N * A) / N
Bo = N * B
Co = C / N

sys_c = ss(Ac, Bc, Cc, 0);
sys_o = ss(Ao, Bo, Co, 0);
y_c = step(sys_c, t);
y_o = step(sys_o, t);

fprintf('Максимальное отклонение управляемой формы: %.3e\n', max(abs(y_old - y_c)));
fprintf('Максимальное отклонение наблюдаемой формы: %.3e\n', max(abs(y_old - y_o)));
