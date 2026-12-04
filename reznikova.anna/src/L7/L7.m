clear;
clc;
close all;

%% 1. Исходные данные
n = 2;
A  = [1, -15;
      1,  -3];
B  = [2; 0];
CT = [2; 1];
C  = CT.';  
M  = [5, 0;
      6, 2];

%% 2. Замена базиса
M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;
disp('A в новом базисе:'); disp(A_new);
disp('B в новом базисе:'); disp(B_new);
disp('C в новом базисе:'); disp(C_new);

%% 3. Переход к передаточной функции
syms s;
sI_A = s*eye(n) - A;
W_sym = simplify(C * inv(sI_A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
W_tf = tf(num, den);
disp('W(s) (tf) = '); disp(W_tf);

[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
W_new = tf(num_new, den_new);
disp('ya_W(s) (tf) = '); disp(W_new);
fprintf('Передаточная функция новой модели совпадает: %s\n', ...
    mat2str(all(abs(num-num_new) < 1e-9) && all(abs(den-den_new) < 1e-9)));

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
legend('По исходной модели (A,B,C)','По модели в новом базисе','По передаточной функции W(s)','Location','best');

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

%% 6. Канонические формы
% W(s) = (b1*s + b0)/(s^2 + a1*s + a0), D = 0.
a1 = den(2);
a0 = den(3);
b1 = num(end-1);
b0 = num(end);

Ac = [0, -a0; 1, -a1];
Bc = [1; 0];
Cc = [b1, b0 - a1*b1];

Ao = Ac.';
Bo = Cc.';
Co = Bc.';

sys_c = ss(Ac, Bc, Cc, 0);
sys_o = ss(Ao, Bo, Co, 0);
[y_c, ~] = step(sys_c, t);
[y_o, ~] = step(sys_o, t);

figure('Name','Канонические формы','Color','w');
plot(t, y_c, 'r-', 'LineWidth', 1.5); hold on;
plot(t, y_o, 'b--', 'LineWidth', 1.5);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходные процессы канонических моделей');
legend('Управляемая форма', 'Наблюдаемая форма', 'Location', 'best');

fprintf('Максимальное отклонение от исходной модели: управляемая %.2e, наблюдаемая %.2e\n', ...
    max(abs(y_c-y_old)), max(abs(y_o-y_old)));

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
