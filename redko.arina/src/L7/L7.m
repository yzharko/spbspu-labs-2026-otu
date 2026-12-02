clear;
clc;
close all;

n = 2;
A  = [2, 2;
      -15, -3];
B  = [0; 1];
CT = [8; 1];
C  = CT';
M  = [2.5, 2;
      0,   4];

fprintf('det(M) = %g\n', det(M));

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
disp('ya_W(s) (tf) = '); disp(ya_W_tf);
fprintf('Передаточная функция новой модели совпадает: %s\n', ...
    mat2str(all(abs(num-ya_num) < 1e-9) && all(abs(den-ya_dem) < 1e-9)));
fprintf('Полюса системы: '); disp(roots(den).');

t = 0:0.001:12;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

[y_old, ~] = step(sys_old, t);
[y_new, ~] = step(sys_new, t);
[y_tf, ~]  = step(W_tf, t);

figure('Name','Переходные процессы (3 способа)','Color','w');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходной процесс при единичном ступенчатом воздействии');
legend('По исходной модели (A,B,C)','По модели в новом базисе','По передаточной функции W(s)','Location','southeast');

fprintf('max|y_old - y_new| = %.3e\n', max(abs(y_old - y_new)));
fprintf('max|y_old - y_tf|  = %.3e\n', max(abs(y_old - y_tf)));
info = stepinfo(sys_old);
fprintf('y_уст = %.4f, y_max = %.4f, перерегулирование = %.1f %%, t_пп(5%%) = %.3f с\n', ...
    dcgain(sys_old), max(y_old), info.Overshoot, info.SettlingTime);

U = ctrb(A, B);
rank_U = rank(U);
fprintf('\nМатрица управляемости U =\n'); disp(U);
fprintf('det(U) = %g\n', det(U));
fprintf('rank(U) = %d при n = %d -> система %s\n', rank_U, n, ...
    char(ternary(rank_U == n, "управляема", "НЕ управляема")));

N = obsv(A, C);
rank_N = rank(N);
fprintf('\nМатрица наблюдаемости N =\n'); disp(N);
fprintf('det(N) = %g\n', det(N));
fprintf('rank(N) = %d при n = %d -> система %s\n', rank_N, n, ...
    char(ternary(rank_N == n, "наблюдаема", "НЕ наблюдаема")));

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
