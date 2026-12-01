clear;
clc;
close all;

%% 1. Исходные данные
n = 2;
A = [-2, 4; 0.5, -4];
B = [1; 1];
C = [1, 0];      
M = [2, 1; 0, 4];

%% 2. Замена базиса
M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

disp("Матрица А (после замены базиса):");
disp(A_new);

disp("Матрица B (после замены базиса):");
disp(B_new);

disp("Матрица C (после замены базиса):");
disp(C_new);

%% 3. Переход к передаточной функции
syms s;
sI_A = s*eye(n) - A;
W_sym = simplify(C * inv(sI_A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
W_tf = tf(num, den);
disp('Коэффициенты исходной модели:');
fprintf('Числитель:   %s\n', mat2str(num));
fprintf('Знаменатель: %s\n', mat2str(den));

[ya_num, ya_den] = ss2tf(A_new, B_new, C_new, 0);
disp('Коэффициенты модели в новом базисе:');
fprintf('Числитель:   %s\n', mat2str(ya_num));
fprintf('Знаменатель: %s\n', mat2str(ya_den));

same_num = isequal(size(num), size(ya_num)) && all(abs(num - ya_num) < 1e-9);
same_den = isequal(size(den), size(ya_den)) && all(abs(den - ya_den) < 1e-9);
fprintf('\nПередаточные функции совпадают: %s\n', mat2str(same_num && same_den));

%% 4. Моделирование переходного процесса
t = 0:0.01:10;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

[y_old, ~] = step(sys_old, t);
[y_new, ~] = step(sys_new, t);
[y_tf, ~] = step(W_tf, t);

figure('Name','Переходные процессы (3 способа)','Color','w');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходной процесс при единичном ступенчатом воздействии');
legend('По исходной модели (A,B,C)','По модели в новом базисе','По передаточной функции W(s)','Location','southeast');

%% 5. Управляемость и Наблюдаемость
U = ctrb(A, B);
rank_U = rank(U);
fprintf('\nМатрица управляемости U =\n'); disp(U);
fprintf('rank(U) = %d при n = %d -> система %s\n', rank_U, n, ...
    char(ternary(rank_U == n, "управляема", "НЕ управляема")));

N = obsv(A, C);
rank_N = rank(N);
fprintf('\nМатрица наблюдаемости N =\n'); disp(N);
fprintf('rank(N) = %d при n = %d -> система %s\n', rank_N, n, ...
    char(ternary(rank_N == n, "наблюдаема", "НЕ наблюдаема")));

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
