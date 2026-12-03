clear;
clc;
close all;

n = 2;
A = [-1 2; -10 -3];
B = [0.5; 1];
C = [6 1.5];
M = [1 2; 0 2];

An = inv(M)*A*M;
Bn = inv(M)*B;
Cn = C*M;

fprintf('A_нов =\n');
disp(An);
fprintf('B_нов =\n');
disp(Bn);
fprintf('C_нов =\n');
disp(Cn);

syms s;
W_sym = simplify(C*inv(s*eye(n) - A)*B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
W = tf(num, den);
fprintf('W(s) исходной модели: %s / %s\n', mat2str(num), mat2str(den));

[num_new, den_new] = ss2tf(An, Bn, Cn, 0);
fprintf('W(s) в новом базисе: %s / %s\n', mat2str(num_new), mat2str(den_new));
same_new = isequal(size(num), size(num_new)) && ...
           all(abs(num - num_new) < 1e-9) && ...
           isequal(size(den), size(den_new)) && ...
           all(abs(den - den_new) < 1e-9);
fprintf('Передаточные функции совпадают: %d\n', same_new);

Ac = [0 1; -23 -4];
Bc = [0; 1];
Cc = [15 4.5];
Ao = [0 -23; 1 -4];
Bo = [15; 4.5];
Co_c = [0 1];

[num_c, den_c] = ss2tf(Ac, Bc, Cc, 0);
[num_o, den_o] = ss2tf(Ao, Bo, Co_c, 0);
fprintf('W(s) управляемой формы: %s / %s\n', mat2str(num_c), mat2str(den_c));
fprintf('W(s) наблюдаемой формы: %s / %s\n', mat2str(num_o), mat2str(den_o));
same_canon = all(abs(num - num_c) < 1e-9) && ...
             all(abs(den - den_c) < 1e-9) && ...
             all(abs(num - num_o) < 1e-9) && ...
             all(abs(den - den_o) < 1e-9);
fprintf('Канонические формы дают ту же W(s): %d\n', same_canon);

Co = ctrb(A, B);
Ob = obsv(A, C);
fprintf('Матрица управляемости Co =\n');
disp(Co);
fprintf('Ранг матрицы управляемости: %d\n', rank(Co));
fprintf('Матрица наблюдаемости Ob =\n');
disp(Ob);
fprintf('Ранг матрицы наблюдаемости: %d\n', rank(Ob));

sys = ss(A, B, C, 0);
sys_new = ss(An, Bn, Cn, 0);
sys_c = ss(Ac, Bc, Cc, 0);
sys_o = ss(Ao, Bo, Co_c, 0);

figure;
step(sys, sys_new, W, 0:0.001:5);
grid on;
xlabel('t, с');
ylabel('y(t)');
legend('исходная', 'новый базис', 'передаточная функция');

figure;
step(sys, sys_c, sys_o, 0:0.001:5);
grid on;
xlabel('t, с');
ylabel('y(t)');
legend('исходная', 'управляемая форма', 'наблюдаемая форма');
