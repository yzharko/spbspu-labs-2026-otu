clear;
clc;
close all;

n = 2;
A = [1 2; -10 -3];
B = [0; 1];
CT = [8; 2];
C = CT';
M = [-1 0; 0 -1];

M_inv = inv(M);
A_new = M_inv * A * M
B_new = M_inv * B
C_new = C * M

syms s;
sI_A = s * eye(n) - A;
W_sym = simplify(C * inv(sI_A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));
[num, den] = ss2tf(A, B, C, 0);
W_tf = tf(num, den)
[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
W_new = tf(num_new, den_new)
same_tf = all(abs(num - num_new) < 1e-9) && all(abs(den - den_new) < 1e-9);
fprintf('W(s) в исходном и новом базисах совпадают: %d\n', same_tf);

t = 0:0.01:10;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);
y_old = step(sys_old, t);
y_new = step(sys_new, t);
y_tf = step(W_tf, t);

figure('Color', 'w');
plot(t, y_old, 'b-', t, y_new, 'r--', t, y_tf, 'k:', 'LineWidth', 1.6);
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
grid on;
xlabel('t, с', 'Color', 'k');
ylabel('y(t)', 'Color', 'k');
title('Переходный процесс при единичном ступенчатом воздействии', 'Color', 'k');
legend('Исходная модель', 'Новый базис', 'Передаточная функция', 'Location', 'southeast', 'Color', 'w', 'TextColor', 'k');

U = ctrb(A, B)
N = obsv(A, C)
rank_U = rank(U)
rank_N = rank(N)
if rank_U == n && rank_N == n
    disp('Система управляема и наблюдаема.');
end

A_c = U \ (A * U)
B_c = U \ B
C_c = C * U
A_o = (N * A) / N
B_o = N * B
C_o = C / N

sys_c = ss(A_c, B_c, C_c, 0);
sys_o = ss(A_o, B_o, C_o, 0);
y_c = step(sys_c, t);
y_o = step(sys_o, t);

figure('Color', 'w');
plot(t, y_old, 'b-', t, y_c, 'r--', t, y_o, 'k:', 'LineWidth', 1.6);
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
grid on;
xlabel('t, с', 'Color', 'k');
ylabel('y(t)', 'Color', 'k');
title('Переходные процессы исходной и канонических моделей', 'Color', 'k');
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', 'Location', 'southeast', 'Color', 'w', 'TextColor', 'k');
