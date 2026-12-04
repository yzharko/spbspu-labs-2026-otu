clear;
clc;
close all;

n = 2;

A = [0, 2;
    -10, -2];

B = [1; 1];
CT = [5; 0];
C = CT';
D = 0;

M = [0.5, 0;
     6, 2];

M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

disp('M_inv ='); disp(M_inv);
disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

syms s;

W_sym = simplify(C * inv(s*eye(n)-A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, D);
W_tf = tf(num, den);

disp('W(s) исходной модели =');
disp(W_tf);

[num_new, den_new] = ss2tf(A_new, B_new, C_new, D);
W_new = tf(num_new, den_new);

disp('W(s) модели в новом базисе =');
disp(W_new);

fprintf('Передаточные функции совпадают: %s\n', ...
    mat2str(all(abs(num-num_new) < 1e-9) && ...
    all(abs(den-den_new) < 1e-9)));

t = 0:0.01:10;

sys_old = ss(A, B, C, D);
sys_new = ss(A_new, B_new, C_new, D);

y_old = step(sys_old, t);
y_new = step(sys_new, t);
y_tf = step(W_tf, t);

figure('Color', 'w');
plot(t, y_old, 'r-', 'LineWidth', 2);
hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on;

xlabel('t, с');
ylabel('y(t)');
title('Сравнение переходных характеристик');
legend('Исходная модель', ...
       'Модель в новом базисе', ...
       'Передаточная функция W(s)', ...
       'Location', 'best');

U = ctrb(A, B);
N = obsv(A, C);

disp('Матрица управляемости U =');
disp(U);
fprintf('rank(U) = %d\n', rank(U));

disp('Матрица наблюдаемости N =');
disp(N);
fprintf('rank(N) = %d\n', rank(N));

a0 = den(3);
a1 = den(2);
b0 = num(3);
b1 = num(2);

A_c = [0, -a0;
       1, -a1];

B_c = [1; 0];
C_c = [b1, b0-a1*b1];

sys_c = ss(A_c, B_c, C_c, D);

disp('Каноническая управляемая форма');
disp('A_c ='); disp(A_c);
disp('B_c ='); disp(B_c);
disp('C_c ='); disp(C_c);
disp(tf(sys_c));

A_o = A_c';
B_o = C_c';
C_o = B_c';

sys_o = ss(A_o, B_o, C_o, D);

disp('Каноническая наблюдаемая форма');
disp('A_o ='); disp(A_o);
disp('B_o ='); disp(B_o);
disp('C_o ='); disp(C_o);
disp(tf(sys_o));

y_c = step(sys_c, t);
y_o = step(sys_o, t);

figure('Color', 'w');
plot(t, y_old, 'r-', 'LineWidth', 2);
hold on;
plot(t, y_c, 'b--', 'LineWidth', 1.5);
plot(t, y_o, 'g:', 'LineWidth', 2);
grid on;

xlabel('t, с');
ylabel('y(t)');
title('Сравнение канонических форм');
legend('Исходная модель', ...
       'Каноническая управляемая форма', ...
       'Каноническая наблюдаемая форма', ...
       'Location', 'best');

fprintf('\nМаксимальные абсолютные отклонения:\n');

fprintf('Новый базис: %.6e\n', ...
    max(abs(y_old-y_new)));

fprintf('Передаточная функция: %.6e\n', ...
    max(abs(y_old-y_tf)));

fprintf('Управляемая форма: %.6e\n', ...
    max(abs(y_old-y_c)));

fprintf('Наблюдаемая форма: %.6e\n', ...
    max(abs(y_old-y_o)));
