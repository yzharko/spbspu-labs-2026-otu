clear;
clc;
close all;

A = [0.5, 1; -15, -3];
B = [0; 1];
C = [5, 1];
M = [2, 0; 5, 0.5];
n = size(A, 1);
sys = ss(A, B, C, 0);

% 1. Замена базиса x = M*x_new
A_new = M\(A*M);
B_new = M\B;
C_new = C*M;
disp('A в новом базисе:');
disp(A_new);
disp('B в новом базисе:');
disp(B_new);
disp('C в новом базисе:');
disp(C_new);
sys_new = ss(A_new, B_new, C_new, 0);

% 2. Переход к передаточной функции
a1 = -trace(A);
a0 = det(A);
b1 = C*B;
b0 = C*(A + a1*eye(n))*B;
W = tf([b1, b0], [1, a1, a0]);
disp('Передаточная функция по аналитической формуле:');
disp(W);

[num, den] = ss2tf(A, B, C, 0);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
disp('Коэффициенты по ss2tf:');
disp([num, den; num_new, den_new]);

% 3. Отклик на единичную ступень при нулевых начальных условиях
t = 0:0.01:10;
y = step(sys, t);
y_new = step(sys_new, t);
y_tf = step(W, t);
fprintf('Макс. расхождение с исходным откликом: новый базис %.2e, W(s) %.2e\n', ...
    max(abs(y - y_new)), max(abs(y - y_tf)));

figure('Theme', 'light');
plot(t, y, '-', t, y_new, '--', t, y_tf, ':', 'LineWidth', 1.5);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Переходные характеристики трёх моделей');
legend('Исходная модель', 'Новый базис', 'Передаточная функция', 'Location', 'best');

% 4. Управляемость, наблюдаемость и канонические формы
U = ctrb(A, B);
N = obsv(A, C);
disp('Матрица управляемости:'); disp(U);
disp('Матрица наблюдаемости:'); disp(N);
fprintf('Ранги: управляемость %d, наблюдаемость %d (порядок системы %d)\n', ...
    rank(U), rank(N), n);

Ac = [0, -a0; 1, -a1];
Bc = [1; 0];
Cc = [b1, b0 - a1*b1];
Ao = Ac.';
Bo = Cc.';
Co = Bc.';
disp('Управляемая форма (A, B, C):');
disp(Ac);
disp(Bc);
disp(Cc);
disp('Наблюдаемая форма (A, B, C):');
disp(Ao);
disp(Bo);
disp(Co);

y_c = step(ss(Ac, Bc, Cc, 0), t);
y_o = step(ss(Ao, Bo, Co, 0), t);
fprintf('Макс. расхождение с исходным откликом: управляемая %.2e, наблюдаемая %.2e\n', ...
    max(abs(y - y_c)), max(abs(y - y_o)));

figure('Theme', 'light');
plot(t, y, '-', t, y_c, '--', t, y_o, ':', 'LineWidth', 1.5);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Переходные характеристики канонических форм');
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', 'Location', 'best');
