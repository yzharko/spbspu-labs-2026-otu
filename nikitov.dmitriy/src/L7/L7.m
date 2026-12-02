clear;
clc;

A = [-0.5 2; -12 -4];
B = [1; 1];
C = [5 0.5];
M = [1 5; 0 2];

Anew = M \ (A * M);
Bnew = M \ B;
Cnew = C * M;
disp('Матрицы нового базиса [A B; C D]');
disp([Anew Bnew; Cnew 0]);

a1 = -trace(A);
a0 = det(A);
b1 = C * B;
b0 = C * (A + a1 * eye(2)) * B;
W = tf([b1 b0], [1 a1 a0]);
fprintf('W(s) = (%.4g*s + %.4g) / (s^2 + %.4g*s + %.4g)\n', b1, b0, a1, a0);

[num, den] = ss2tf(A, B, C, 0);
[numNew, denNew] = ss2tf(Anew, Bnew, Cnew, 0);
fprintf('Ошибка коэффициентов ss2tf: исходный базис %.2e, новый %.2e\n', ...
    max(abs([num den] - [0 b1 b0 1 a1 a0])), ...
    max(abs([numNew denNew] - [0 b1 b0 1 a1 a0])));

U = ctrb(A, B);
N = obsv(A, C);
disp('Матрица управляемости');
disp(U);
disp('Матрица наблюдаемости');
disp(N);
fprintf('Ранги: управляемость %d, наблюдаемость %d\n', rank(U), rank(N));

Ac = [0 1; -a0 -a1];
Bc = [0; 1];
Cc = [b0 b1];
Ao = Ac.';
Bo = Cc.';
Co = Bc.';

t = (0:0.01:4).';
y = step(ss(A, B, C, 0), t);
yNew = step(ss(Anew, Bnew, Cnew, 0), t);
yTf = step(W, t);
yC = step(ss(Ac, Bc, Cc, 0), t);
yO = step(ss(Ao, Bo, Co, 0), t);
fprintf('Максимальные расхождения с исходным откликом:\n');
fprintf('Новый базис: %.2e, W(s): %.2e\n', max(abs(y - yNew)), max(abs(y - yTf)));
fprintf('Управляемая форма: %.2e, наблюдаемая: %.2e\n', max(abs(y - yC)), max(abs(y - yO)));

figure('Name', 'Сравнение моделей', 'Theme', 'light', 'Position', [100 130 900 410]);
plot(t, y, 'k-', 'LineWidth', 2);
hold on;
plot(t, yNew, 'b--', 'LineWidth', 1.2);
plot(t, yTf, 'ro', 'MarkerIndices', 11:25:numel(t), 'MarkerSize', 4);
grid on;
xlabel('Время, с');
ylabel('y(t)');
legend('Исходная модель', 'Новый базис', 'W(s)', 'Location', 'southeast');

figure('Name', 'Сравнение канонических форм', 'Theme', 'light', 'Position', [120 150 900 410]);
plot(t, y, 'k-', 'LineWidth', 2);
hold on;
plot(t, yC, 'b--', 'LineWidth', 1.2);
plot(t, yO, 'ro', 'MarkerIndices', 11:25:numel(t), 'MarkerSize', 4);
grid on;
xlabel('Время, с');
ylabel('y(t)');
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', 'Location', 'southeast');
