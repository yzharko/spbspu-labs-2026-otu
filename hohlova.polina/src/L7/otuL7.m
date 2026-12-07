clear;
clc;
close all;

n = 2;
A = [-0.5,  2;
     -12,   -4];
B = [1; 1];
CT = [5; 0.5];
C = CT.';
D = 0;
M = [1, 5;
     0, 2];
tol = 1e-9;

%% Замена базиса
A_new = M \ (A * M);
B_new = M \ B;
C_new = C * M;

disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

%% Переход к передаточной функции
adj_const = A - trace(A) * eye(n);
den_analytic = [1, -trace(A), det(A)];
num_analytic = [0, C * B, C * adj_const * B];

sys_old = ss(A, B, C, D);
sys_new = ss(A_new, B_new, C_new, D);
if exist('ss2tf', 'file') || exist('ss2tf', 'builtin')
    [num, den] = ss2tf(A, B, C, D);
    [num_new, den_new] = ss2tf(A_new, B_new, C_new, D);
else
    [num, den] = tfdata(tf(sys_old), 'v');
    [num_new, den_new] = tfdata(tf(sys_new), 'v');
end

num = [zeros(1, numel(den) - numel(num)), num];
num_new = [zeros(1, numel(den_new) - numel(num_new)), num_new];
W_tf = tf(num, den);
assert(max(abs([num - num_analytic, den - den_analytic])) < tol, ...
    'Коэффициенты численного и аналитического расчёта расходятся.');
assert(max(abs([num - num_new, den - den_new])) < tol, ...
    'Коэффициенты передаточной функции после замены базиса расходятся.');
fprintf('W(s) = (%g*s %+g) / (s^2 %+g*s %+g)\n', ...
    num_analytic(2), num_analytic(3), den_analytic(2), den_analytic(3));

%% Моделирование переходного процесса тремя способами
t = (0:0.01:10).';
y_old = step(sys_old, t);
y_new = step(sys_new, t);
y_tf = step(W_tf, t);

plotResponses(t, y_old, y_new, y_tf, ...
    'Сравнение переходных процессов', ...
    {'Исходная модель', 'Модель в новом базисе', 'Передаточная функция W(s)'});

compareResponses(y_old, y_new, y_tf, ...
    'Новый базис', 'Передаточная функция', tol);

%% Управляемость и наблюдаемость по Калману
U = ctrb(A, B);  % U = [B, A*B]
N = obsv(A, C);  % N = [C; C*A]
rank_U = rank(U);
rank_N = rank(N);

assert(rank_U == n && rank_N == n, 'Для варианта 2 ожидаются полные ранги U и N.');
disp('Матрица управляемости U ='); disp(U);
disp('Матрица наблюдаемости N ='); disp(N);
fprintf('rank(U) = %d, rank(N) = %d, n = %d\n', rank_U, rank_N, n);

%% Канонические управляемая и наблюдаемая формы
a1 = den_analytic(2);
a0 = den_analytic(3);

M_c = U;
A_c = [0, -a0;
       1, -a1];
B_c = [1; 0];
C_c = C * M_c;
assert(norm(A_c - (M_c \ (A * M_c)), inf) < tol && ...
       norm(B_c - (M_c \ B), inf) < tol, 'Ошибка перехода к управляемой форме.');

A_o = [0,   1;
       -a0, -a1];
B_o = N * B;
C_o = [1, 0];
assert(norm(A_o - (N * A) / N, inf) < tol && ...
       norm(C_o - C / N, inf) < tol, 'Ошибка перехода к наблюдаемой форме.');

disp('Управляемая форма, x = M_c*x_c');
disp('M_c ='); disp(M_c);
disp('A_c ='); disp(A_c);
disp('B_c ='); disp(B_c);
disp('C_c ='); disp(C_c);
disp('Наблюдаемая форма, x_o = N*x');
disp('A_o ='); disp(A_o);
disp('B_o ='); disp(B_o);
disp('C_o ='); disp(C_o);

%% Сравнение переходных процессов канонических форм
sys_c = ss(A_c, B_c, C_c, D);
sys_o = ss(A_o, B_o, C_o, D);
y_c = step(sys_c, t);
y_o = step(sys_o, t);

plotResponses(t, y_old, y_c, y_o, ...
    'Переходные процессы канонических форм', ...
    {'Исходная модель', 'Управляемая форма', 'Наблюдаемая форма'});

compareResponses(y_old, y_c, y_o, 'Управляемая форма', 'Наблюдаемая форма', tol);

function compareResponses(y_ref, y_second, y_third, name_second, name_third, tol)
    err_second = max(abs(y_ref - y_second));
    err_third = max(abs(y_ref - y_third));
    fprintf('%s, max |y - y_исх| = %.3e\n', name_second, err_second);
    fprintf('%s, max |y - y_исх| = %.3e\n', name_third, err_third);
    assert(max(err_second, err_third) < tol, ...
        'Расхождение переходных процессов превышает заданный допуск.');
end

function plotResponses(t, y_ref, y_second, y_third, heading, labels)
    fig = figure('Name', heading, 'Color', 'w', 'Position', [100, 100, 900, 490]);
    ax = axes('Parent', fig, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    plot(ax, t, y_ref, 'r-', 'LineWidth', 1.6);
    hold(ax, 'on');
    plot(ax, t, y_second, 'b--o', 'LineWidth', 1.2, ...
        'MarkerSize', 5, 'MarkerIndices', 16:55:numel(t));
    plot(ax, t, y_third, 'g:d', 'Color', [0, 0.45, 0.25], 'LineWidth', 1.3, ...
        'MarkerSize', 5, 'MarkerIndices', 39:55:numel(t));
    grid(ax, 'on');
    xlim(ax, [t(1), t(end)]);
    xlabel(ax, 't, с');
    ylabel(ax, 'y(t)');
    title(ax, heading, 'Color', 'k');
    legend(ax, labels, 'Location', 'southeast', 'Color', 'w', 'TextColor', 'k');
end

