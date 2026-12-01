clear;
clc;
close all;

n = 2;
A = [1, 1; -15, -2];
B = [0; 1];
CT = [10; 1];
C = CT';
M = [2, 8; 0, 2];

fprintf('=== Исходные данные (вариант 8) ===\n');
disp('A ='); disp(A);
disp('B ='); disp(B);
disp('C ='); disp(C);
disp('M ='); disp(M);
fprintf('det(M) = %g (должен быть не равен 0)\n', det(M));

M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

fprintf('\n=== Модель в новом базисе ===\n');
disp('M^-1 ='); disp(M_inv);
disp('A_new = M^-1*A*M ='); disp(A_new);
disp('B_new = M^-1*B ='); disp(B_new);
disp('C_new = C*M ='); disp(C_new);

syms s;
sI_A = s*eye(n) - A;
fprintf('\n=== Передаточная функция ===\n');
disp('(sI - A) ='); disp(sI_A);
fprintf('det(sI - A) = %s\n', char(expand(det(sI_A))));
disp('(sI - A)^-1 ='); disp(simplify(inv(sI_A)));
W_sym = simplify(C * inv(sI_A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
W_tf = tf(num, den);
disp('W(s) (tf) = '); disp(W_tf);

[ya_num, ya_dem] = ss2tf(A_new, B_new, C_new, 0);
ya_W_tf = tf(ya_num, ya_dem);
disp('ya_W(s) (tf) = '); disp(ya_W_tf);
fprintf('Передаточная функция новой модели совпадает: %s\n', ...
    mat2str(all(abs(num-ya_num) < 1e-6) && all(abs(den-ya_dem) < 1e-6)));

fprintf('Полюса системы: '); disp(roots(den).');
fprintf('Коэффициент усиления W(0) = %g\n', num(end)/den(end));

t = 0:0.01:10;
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

[y_old, ~] = step(sys_old, t);
[y_new, ~] = step(sys_new, t);
[y_tf, ~]  = step(W_tf, t);

fprintf('\nmax|y_old - y_new| = %.3e\n', max(abs(y_old - y_new)));
fprintf('max|y_old - y_tf | = %.3e\n', max(abs(y_old - y_tf)));

figure('Name','Переходные процессы (3 способа)','Color','k');
plot(t, y_old, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_new, 'b--', 'LineWidth', 1.5);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходной процесс при единичном ступенчатом воздействии');
legend('По исходной модели (A,B,C)','По модели в новом базисе','По передаточной функции W(s)','Location','southeast');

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
fprintf('det(U) = %g, det(N) = %g\n', det(U), det(N));

den_n = den / den(1);
num_n = num / den(1);

Ac = [zeros(n-1,1), eye(n-1);
      -fliplr(den_n(2:end))];
Bc = [zeros(n-1,1); 1];
Cc = fliplr(num_n(2:end));

Ao = Ac';
Bo = Cc';
Co = Bc';

fprintf('\n=== Каноническая управляемая форма ===\n');
disp('A_упр ='); disp(Ac);
disp('B_упр ='); disp(Bc);
disp('C_упр ='); disp(Cc);

fprintf('=== Каноническая наблюдаемая форма ===\n');
disp('A_наб ='); disp(Ao);
disp('B_наб ='); disp(Bo);
disp('C_наб ='); disp(Co);

[numc, denc] = ss2tf(Ac, Bc, Cc, 0);
[numo, deno] = ss2tf(Ao, Bo, Co, 0);
fprintf('W(s) упр. совпадает с исходной: %s\n', ...
    mat2str(all(abs(numc-num) < 1e-6) && all(abs(denc-den) < 1e-6)));
fprintf('W(s) наб. совпадает с исходной: %s\n', ...
    mat2str(all(abs(numo-num) < 1e-6) && all(abs(deno-den) < 1e-6)));

fprintf('rank ctrb(упр) = %d, rank obsv(упр) = %d\n', rank(ctrb(Ac,Bc)), rank(obsv(Ac,Cc)));
fprintf('rank ctrb(наб) = %d, rank obsv(наб) = %d\n', rank(ctrb(Ao,Bo)), rank(obsv(Ao,Co)));

sys_c = ss(Ac, Bc, Cc, 0);
sys_o = ss(Ao, Bo, Co, 0);
[y_c, ~] = step(sys_c, t);
[y_o, ~] = step(sys_o, t);

fprintf('max|y_old - y_упр| = %.3e\n', max(abs(y_old - y_c)));
fprintf('max|y_old - y_наб| = %.3e\n', max(abs(y_old - y_o)));

figure('Name','Канонические формы','Color','k');
plot(t, y_old, 'r-', 'LineWidth', 2.5); hold on;
plot(t, y_c, 'b--', 'LineWidth', 1.8);
plot(t, y_o, 'g:', 'LineWidth', 2.2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходные характеристики: исходная и канонические модели');
legend('Исходная модель','Каноническая управляемая','Каноническая наблюдаемая','Location','southeast');

figure('Name','Все модели','Color','k');
plot(t, y_old, 'r-', t, y_new, 'b--', t, y_tf, 'g:', t, y_c, 'm-.', t, y_o, 'k:', 'LineWidth', 1.5);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Сравнение всех пяти моделей');
legend('Исходная','Новый базис','W(s)','Упр. форма','Наб. форма','Location','southeast');

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
