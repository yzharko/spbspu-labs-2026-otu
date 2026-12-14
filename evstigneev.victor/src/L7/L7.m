clear;
clc;
close all;

A = [-0.5 2; -12 -4];
B = [1; 1];
C = [5 0.5];
M = [1 5; 0 2];
D = 0;
n = size(A, 1);
tol = 1e-9;
sys = ss(A, B, C, D);

A_new = M \ (A*M);
B_new = M \ B;
C_new = C*M;
sys_new = ss(A_new, B_new, C_new, D);
fprintf('Матрицы модели в новом базисе\n');
disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

a1 = -trace(A);
a0 = det(A);
b1 = C*B;
b0 = C*(A + a1*eye(n))*B;
den_exact = [1 a1 a0];
num_exact = [0 b1 b0];
disp('Аналитическая W(s) =');
disp(tf(num_exact, den_exact));
[num, den] = ss2tf(A, B, C, D);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, D);
W = tf(num, den);
disp('W(s) по ss2tf ='); disp(W);
err_tf = max(abs([num-num_exact, den-den_exact, ...
                  num_new-num_exact, den_new-den_exact]));
fprintf('Максимальное отклонение коэффициентов %.3e\n', err_tf);

t = (0:0.01:4).';
y = step(sys, t);
y_new = step(sys_new, t);
y_tf = step(W, t);
fprintf('Максимумы |y - y_new| и |y - y_tf| %.3e, %.3e\n', ...
        norm(y-y_new, inf), norm(y-y_tf, inf));
plotResponses(t, y, y_new, y_tf, 'Переходные характеристики', ...
    {'Исходная модель', 'Новый базис', 'Передаточная функция'});
fprintf('Полюса системы\n'); disp(pole(sys));
fprintf('Установившееся значение выхода %.8f\n', dcgain(W));

err_new = 0;
err_tf = 0;
for k = 1:401  
    d_new = abs(y(k) - y_new(k));
    d_tf = abs(y(k) - y_tf(k));
    if d_new > err_new
        err_new = d_new;
    end
    if d_tf > err_tf
        err_tf = d_tf;
    end
end
fprintf('Новый базис: %.2e\n', err_new);
fprintf('Передаточная функция: %.2e\n', err_tf);

U = ctrb(A, B);
N = obsv(A, C);
rU = rank(U);
rN = rank(N);
disp('Матрица управляемости U ='); disp(U);
disp('Матрица наблюдаемости N ='); disp(N);
fprintf('rank(U) = %d, rank(N) = %d, n = %d\n', rU, rN, n);
fprintf('det(U) = %.4g, det(N) = %.4g\n', det(U), det(N));

A_c = [0 -a0; 1 -a1];
B_c = [1; 0];
C_c = C*U;
A_o = A_c.';
B_o = N*B;
C_o = [1 0];
disp('A_c ='); disp(A_c);
disp('B_c ='); disp(B_c);
disp('C_c ='); disp(C_c);
disp('A_o ='); disp(A_o);
disp('B_o ='); disp(B_o);
disp('C_o ='); disp(C_o);
sys_c = ss(A_c, B_c, C_c, D);
sys_o = ss(A_o, B_o, C_o, D);
y_c = step(sys_c, t);
y_o = step(sys_o, t);
fprintf('Максимумы |y - y_c| и |y - y_o| %.3e, %.3e\n', ...
        norm(y-y_c, inf), norm(y-y_o, inf));
plotResponses(t, y, y_c, y_o, 'Переходные характеристики канонических форм', ...
    {'Исходная модель', 'Управляемая форма', 'Наблюдаемая форма'});

function plotResponses(t, y1, y2, y3, heading, labels)
    figure('Name', heading, 'Color', 'w');
    plot(t, y1, '-', 'Color', [0.12 0.35 0.70], 'LineWidth', 1.8);
    hold on;
    k2 = 21:40:numel(t);
    k3 = 41:40:numel(t);
    plot(t(k2), y2(k2), 'o', 'Color', [0.75 0.18 0.20], 'MarkerSize', 5);
    plot(t(k3), y3(k3), 'x', 'Color', [0.15 0.52 0.28], 'MarkerSize', 6);
    grid on;
    xlim([t(1) t(end)]);
    xlabel('t, с');
    ylabel('y(t)');
    title(heading);
    legend(labels, 'Location', 'southeast');
end
