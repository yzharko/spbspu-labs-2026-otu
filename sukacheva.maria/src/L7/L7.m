clear;
clc;
close all;

%% 1. Исходные данные и структурная схема
n = 2;
A = [-0.5,  2;
     -12,  -4];
B = [1; 1];
CT = [5; 0.5];
C = CT';
M = [1, 5;
     0, 2];

%% 2. Замена базиса
M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

%% 3. Переход к передаточной функции
syms s;
sI_A = s * eye(n) - A;
sI_A_inv = [s + 4, 2; -12, s + 0.5] / det(sI_A);
W_sym = simplify(C * sI_A_inv * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
W_tf = tf(num, den);
disp('W(s) (tf) ='); disp(W_tf);

[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
W_tf_new = tf(num_new, den_new);
disp('W(s) в новом базисе ='); disp(W_tf_new);
fprintf('Передаточные функции совпадают: %s\n', mat2str(all(abs(num - num_new) < 1e-9) && all(abs(den - den_new) < 1e-9)));

%% 4. Моделирование переходного процесса
t = 0:0.01:10;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

y_old = step(sys_old, t);
y_new = step(sys_new, t);
y_tf = step(W_tf, t);

figure('Name', 'Переходные процессы (3 способа)', 'Color', 'w');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходной процесс при единичном ступенчатом воздействии');
legend('Исходная модель', 'Модель в новом базисе', 'Передаточная функция W(s)', 'Location', 'southeast');

fprintf('Максимальное отклонение модели в новом базисе: %.2e\n', max(abs(y_old - y_new)));
fprintf('Максимальное отклонение модели по W(s): %.2e\n', max(abs(y_old - y_tf)));

%% 5. Управляемость и наблюдаемость
U = ctrb(A, B);
N = obsv(A, C);
rank_U = rank(U);
rank_N = rank(N);

disp('Матрица управляемости U ='); disp(U);
fprintf('rank(U) = %d при n = %d\n', rank_U, n);
if rank_U == n
    disp('Система управляема');
end

disp('Матрица наблюдаемости N ='); disp(N);
fprintf('rank(N) = %d при n = %d\n', rank_N, n);
if rank_N == n
    disp('Система наблюдаема');
end

%% 6. Канонические формы
a0 = den(3);
a1 = den(2);

A_c = [0, -a0;
       1, -a1];
B_c = [1; 0];
M_c = U / ctrb(A_c, B_c);
C_c = C * M_c;

A_o = [0,    1;
       -a0, -a1];
C_o = [1, 0];
M_o = N \ obsv(A_o, C_o);
B_o = M_o \ B;

disp('A_c ='); disp(A_c);
disp('B_c ='); disp(B_c);
disp('C_c ='); disp(C_c);
disp('A_o ='); disp(A_o);
disp('B_o ='); disp(B_o);
disp('C_o ='); disp(C_o);

y_c = step(ss(A_c, B_c, C_c, 0), t);
y_o = step(ss(A_o, B_o, C_o, 0), t);

figure('Name', 'Переходные процессы канонических форм', 'Color', 'w');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_c, 'b--', 'LineWidth', 1.5);
plot(t, y_o, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Сравнение переходных процессов канонических форм');
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', 'Location', 'southeast');

fprintf('Максимальное отклонение управляемой формы: %.2e\n', max(abs(y_old - y_c)));
fprintf('Максимальное отклонение наблюдаемой формы: %.2e\n', max(abs(y_old - y_o)));
