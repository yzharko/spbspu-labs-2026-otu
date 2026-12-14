clear; clc; close all;

n = 2;
A = [0.5, 1; -15, -3];
B = [0; 1];
C = [5, 1];
D = 0;
M = [2, 0; 5, 0.5];

A_new = inv(M) * A * M;
B_new = inv(M) * B;
C_new = C * M;

fprintf('=== Пункт 2: Матрицы в новом базисе ===\n');
disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

[num, den] = ss2tf(A, B, C, D);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, D);

W_orig = tf(num, den);
W_new  = tf(num_new, den_new);

fprintf('=== Пункт 3: Передаточная функция ===\n');
disp('W(s) из исходной модели:'); W_orig
disp('W(s) из нового базиса:');   W_new

t = linspace(0, 10, 1001);

sys_orig = ss(A, B, C, D);
sys_new  = ss(A_new, B_new, C_new, D);

y_orig = step(sys_orig, t);
y_new  = step(sys_new, t);
y_tf   = step(W_orig, t);

fprintf('=== Пункт 4: Проверка совпадения откликов ===\n');
fprintf('Макс. отклонение (Новый базис vs Исходная): %.2e\n', max(abs(y_new - y_orig)));
fprintf('Макс. отклонение (ПФ W(s) vs Исходная):     %.2e\n\n', max(abs(y_tf - y_orig)));

figure('Name', 'Сравнение переходных процессов', 'Color', 'w');
plot(t, y_orig, 'b-', 'LineWidth', 2.5); hold on;
plot(t, y_new, 'r--', 'LineWidth', 2);
plot(t, y_tf, 'g:', 'LineWidth', 2);
grid on;
title('Переходные характеристики системы (Вариант 4)');
xlabel('Время t, с');
ylabel('Выходной сигнал y(t)');
legend('Исходная модель (A, B, C)', 'Модель в новом базисе', 'Передаточная функция W(s)', ...
    'Location', 'southeast');

U = ctrb(A, B);
N = obsv(A, C);

fprintf('=== Задание (*): Управляемость и наблюдаемость ===\n');
disp('Матрица управляемости U ='); disp(U);
disp('Матрица наблюдаемости N ='); disp(N);
fprintf('rank(U) = %d (n = %d) -> ', rank(U), n);
if rank(U) == n, fprintf('Система полностью управляема\n'); else, fprintf('Не управляема\n'); end

fprintf('rank(N) = %d (n = %d) -> ', rank(N), n);
if rank(N) == n, fprintf('Система полностью наблюдаема\n\n'); else, fprintf('Не наблюдаема\n\n'); end

A_c = [0, -den(3); 1, -den(2)];
B_c = [1; 0];
T_c = U * inv(ctrb(A_c, B_c));
C_c = C * T_c;

A_o = A_c';
B_o = C_c';
C_o = B_c';

fprintf('=== Задание (*): Канонические формы ===\n');
disp('Управляемая форма (A_c, B_c, C_c):');
disp(A_c); disp(B_c); disp(C_c);

disp('Наблюдаемая форма (A_o, B_o, C_o):');
disp(A_o); disp(B_o); disp(C_o);

y_c = step(ss(A_c, B_c, C_c, D), t);
y_o = step(ss(A_o, B_o, C_o, D), t);

fprintf('Макс. отклонение (Управляемая форма): %.2e\n', max(abs(y_c - y_orig)));
fprintf('Макс. отклонение (Наблюдаемая форма): %.2e\n', max(abs(y_o - y_orig)));

figure('Name', 'Канонические формы', 'Color', 'w');
plot(t, y_orig, 'k-', 'LineWidth', 2.5); hold on;
plot(t, y_c, 'm--', 'LineWidth', 2);
plot(t, y_o, 'c:', 'LineWidth', 2);
grid on;
title('Сравнение канонических форм с исходной системой');
xlabel('Время t, с');
ylabel('Выходной сигнал y(t)');
legend('Исходная модель', 'Каноническая управляемая форма', 'Каноническая наблюдаемая форма', ...
    'Location', 'southeast');
