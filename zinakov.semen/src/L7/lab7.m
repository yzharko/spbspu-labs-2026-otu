clear; clc; close all;

n = 2;
A  = [0.5, -10;
      1,   -2];
B  = [0; 1];
CT = [3; 1];
C  = CT';      
M  = [4,  0;
     -2, 0.5];

M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

syms s;
sI_A = s*eye(n) - A;
W_sym = simplify(C * inv(sI_A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
W_tf = tf(num, den);
disp('W(s) (tf) = '); disp(W_tf);

[ya_num, ya_den] = ss2tf(A_new, B_new, C_new, 0);
ya_W_tf = tf(ya_num, ya_den);
disp('ya W(s) (tf) = '); disp(ya_W_tf);
fprintf('Передаточная функция новой модели совпадает: %s\n', ...
    mat2str(all(abs(num - ya_num) < 1e-9) && all(abs(den - ya_den) < 1e-9)));

t = 0:0.01:10;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

[y1, ~] = step(sys_old, t);
[y2, ~] = step(sys_new, t);
[y3, ~] = step(W_tf, t);

figure('Name', 'Переходные процессы (3 способа)', 'Color', 'w');
plot(t, y1, 'r-',  'LineWidth', 1.5); hold on;
plot(t, y2, 'b--', 'LineWidth', 1.5);
plot(t, y3, 'g:',  'LineWidth', 2);
grid on;
xlabel('t, с');
ylabel('y(t)');
title('Переходной процесс при единичном ступенчатом воздействии');
legend('По исходной модели (A,B,C)', 'По модели в новом базисе', ...
       'По передаточной функции W(s)', 'Location', 'southeast');

U = ctrb(A, B);
rank_U = rank(U);
fprintf('\nМатрица управляемости Uc =\n'); disp(U);
fprintf('rank(Uc) = %d при n = %d -> система %s\n', rank_U, n, ...
    char(ternary(rank_U == n, "управляема", "НЕ управляема")));

N = obsv(A, C);
rank_N = rank(N);
fprintf('\nМатрица наблюдаемости Uo =\n'); disp(N);
fprintf('rank(Uo) = %d при n = %d -> система %s\n', rank_N, n, ...
    char(ternary(rank_N == n, "наблюдаема", "НЕ наблюдаема")));

b1 = num(2);
b0 = num(3);
a1 = den(2);
a0 = den(3);

Ac = [0, -a0;
      1, -a1];
Bc = [1; 0];
Cc = [b1, b0 - b1*a1];

Ao = [0,   1;
     -a0, -a1];
Bo = [b1; b0 - b1*a1];
Co = [1, 0];

disp('Матрицы канонической управляемой формы (Ac, Bc, Cc):');
disp(Ac); disp(Bc); disp(Cc);

disp('Матрицы канонической наблюдаемой формы (Ao, Bo, Co):');
disp(Ao); disp(Bo); disp(Co);

sys_c = ss(Ac, Bc, Cc, 0);
sys_o = ss(Ao, Bo, Co, 0);

[yc, ~] = step(sys_c, t);
[yo, ~] = step(sys_o, t);

figure('Name', 'Канонические формы', 'Color', 'w');
subplot(2, 1, 1);
plot(t, yc, 'b-', 'LineWidth', 1.5);
grid on;
xlabel('t, с');
ylabel('y(t)');
title('Каноническая управляемая форма');

subplot(2, 1, 2);
plot(t, yo, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('t, с');
ylabel('y(t)');
title('Каноническая наблюдаемая форма');

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
