clear;
clc;
close all;

%% Исходная модель
n = 2;
A = [0.5 1;
    -15 -3];
B = [0; 1];
CT = [5; 1];
C = CT';
D = 0;
sys_initial = ss(A, B, C, D);

%% Замена базиса
M = [2 0;
    5 0.5];
A_new = M \ (A * M);
B_new = M \ B;
C_new = C * M;
sys_new = ss(A_new, B_new, C_new, D);

disp('Матрицы в новом базисе:');
disp(A_new);
disp(B_new);
disp(C_new);

%% Передаточная функция
syms s;
W_sym = simplify(C * ((s * eye(n) - A) \ B));
fprintf('Аналитическая передаточная функция: %s\n', char(W_sym));
[num, den] = ss2tf(A, B, C, D);
W_tf = tf(num, den);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, D);
W_new = tf(num_new, den_new);
disp('Передаточная функция исходной модели:');
disp(W_tf);
disp('Передаточная функция в новом базисе:');
disp(W_new);
disp('Полюса системы:');
disp(pole(sys_initial));

%% Управляемость и наблюдаемость
U = ctrb(A, B);
N = obsv(A, C);
rank_U = rank(U);
rank_N = rank(N);
disp('Матрица управляемости:');
disp(U);
fprintf('Ранг матрицы управляемости: %d из %d.\n', rank_U, n);
disp('Матрица наблюдаемости:');
disp(N);
fprintf('Ранг матрицы наблюдаемости: %d из %d.\n', rank_N, n);

%% Канонические формы
[A_control, B_control, C_control, D_control] = tf2ss(num, den);
sys_control = ss(A_control, B_control, C_control, D_control);
A_observe = A_control';
B_observe = C_control';
C_observe = B_control';
sys_observe = ss(A_observe, B_observe, C_observe, D_control);
M_control = U / ctrb(A_control, B_control);
M_observe = N \ obsv(A_observe, C_observe);
disp('Преобразования к управляемой и наблюдаемой формам:');
disp(M_control);
disp(M_observe);

%% Переходные характеристики
out = fullfile(fileparts(mfilename('fullpath')), 'results_L7');
if ~isfolder(out)
    mkdir(out);
end
time = 0:0.01:6;

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 420]);
step(sys_initial, 'b', sys_new, 'r--', W_tf, 'k:', time);
grid on;
xlabel('t');
ylabel('y(t)');
title('Сравнение трёх моделей');
legend('Исходная', 'Новый базис', 'Передаточная функция', 'Location', 'southeast');
exportgraphics(fig, fullfile(out, 'comparison.png'), 'Resolution', 185);
close(fig);

fig = figure('Visible', 'off', 'Theme', 'light', 'Color', 'w', ...
    'Position', [100 100 850 420]);
step(sys_initial, 'b', sys_control, 'r--', sys_observe, 'k:', time);
grid on;
xlabel('t');
ylabel('y(t)');
title('Сравнение канонических форм');
legend('Исходная', 'Управляемая', 'Наблюдаемая', 'Location', 'southeast');
exportgraphics(fig, fullfile(out, 'canonical.png'), 'Resolution', 185);
close(fig);

fprintf('Графики сохранены в %s\n', out);
