clear;
clc;
close all;

n = 2;
A  = [-1, 1;
      -8, -1];
B  = [0.5; 1];
CT = [5; 1];
C  = CT';
M  = [5, 0;
      5, 1];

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

[ya_num, ya_dem] = ss2tf(A_new, B_new, C_new, 0);
ya_W_tf = tf(ya_num, ya_dem);
disp('W_new(s) (tf) = '); disp(ya_W_tf);
fprintf('Передаточная функция новой модели совпадает: %s\n', ...
    mat2str(all(abs(num-ya_num) < 1e-9) && all(abs(den-ya_dem) < 1e-9)));

t = 0:0.01:10;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

[y_old, ~] = step(sys_old, t);
[y_new, ~] = step(sys_new, t);
[y_tf, ~] = step(W_tf, t);

figure('Name','Переходные процессы','Color','w');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходный процесс при единичном ступенчатом воздействии');
legend('По исходной модели (A,B,C)','По модели в новом базисе','По передаточной функции W(s)','Location','best');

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

% W(s) = (b1*s + b0)/(s^2 + a1*s + a0)
a1 = den(2); a0 = den(3); b1 = num(2); b0 = num(3);

A_c = [0, -a0; 1, -a1];  B_c = [1; 0];  C_c = [b1, b0 - a1*b1];   % управляемая
A_o = A_c';               B_o = C_c';   C_o = B_c';                % наблюдаемая
fprintf('\nУправляемая: A = [0 %g; 1 %g], B = [1; 0], C = [%g %g]\n', -a0, -a1, b1, b0-a1*b1);
fprintf('Наблюдаемая: A = [0 1; %g %g], B = [%g; %g], C = [1 0]\n', -a0, -a1, b1, b0-a1*b1);

[num_c, den_c] = ss2tf(A_c, B_c, C_c, 0);
[num_o, den_o] = ss2tf(A_o, B_o, C_o, 0);
fprintf('ss2tf канонических форм совпадает с W(s): %s\n', ...
    mat2str(all(abs(num_c-num) < 1e-9) && all(abs(den_c-den) < 1e-9) && ...
             all(abs(num_o-num) < 1e-9) && all(abs(den_o-den) < 1e-9)));

sys_c = ss(A_c, B_c, C_c, 0);
sys_o = ss(A_o, B_o, C_o, 0);
y_c = step(sys_c, t);
y_o = step(sys_o, t);

figure('Name','Сравнение канонических форм','Color','w');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_c, 'b--', 'LineWidth', 1.5);
plot(t, y_o, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Сравнение переходных характеристик канонических форм');
legend('Исходная модель','Каноническая управляемая форма','Каноническая наблюдаемая форма','Location','best');

fprintf('\nmax|y-y_new| = %.2e, max|y-y_tf| = %.2e, max|y-y_c| = %.2e, max|y-y_o| = %.2e\n', ...
    max(abs(y_old-y_new)), max(abs(y_old-y_tf)), max(abs(y_old-y_c)), max(abs(y_old-y_o)));

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
