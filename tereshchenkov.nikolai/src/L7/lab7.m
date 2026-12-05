clear;
clc;
close all;

%% 1. Исходные данные
n = 2;
A = [0.5 1; -15 -3];
B = [0; 1];
C = [5 1];
M = [2 0; 5 0.5];

%% 2. Замена базиса
A_new = M \ (A*M);
B_new = M \ B;
C_new = C*M;
disp('A_нов, B_нов, C_нов:');
disp(A_new);
disp(B_new);
disp(C_new);

%% 3. Переход к передаточной функции
[num, den] = ss2tf(A, B, C, 0);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
W_tf = tf(num, den);
disp('W(s) исходной модели:');
disp(W_tf);
disp('W(s) в новом базисе:');
disp(tf(num_new, den_new));

%% 4. Моделирование переходного процесса
t = 0:0.01:10;
y_old = step(ss(A, B, C, 0), t);
y_new = step(ss(A_new, B_new, C_new, 0), t);
y_tf = step(W_tf, t);
fprintf('Максимальные расхождения с исходным откликом:\n');
fprintf('Новый базис: %.3e, передаточная функция: %.3e\n', ...
    max(abs(y_new-y_old)), max(abs(y_tf-y_old)));

figure('Color', 'w');
plot(t, y_old, 'LineWidth', 2.5);
hold on;
plot(t, y_new, '--', 'LineWidth', 2);
plot(t, y_tf, ':', 'LineWidth', 1.5);
grid on;
xlabel('t, с');
ylabel('y(t)');
legend('Исходная модель', 'Новый базис', 'Передаточная функция', ...
    'Location', 'southeast');

%% 5. Управляемость и наблюдаемость
U = ctrb(A, B);
N = obsv(A, C);
disp('Матрица управляемости U:');
disp(U);
disp('Матрица наблюдаемости N:');
disp(N);
fprintf('rank(U) = %d, rank(N) = %d, n = %d\n', rank(U), rank(N), n);

%% 6. Канонические формы
A_c = [0 -den(3); 1 -den(2)];
B_c = [1; 0];
T_c = U / ctrb(A_c, B_c);
C_c = C*T_c;

A_o = A_c.';
C_o = B_c.';
T_o = N \ obsv(A_o, C_o);
B_o = T_o \ B;

disp('Управляемая форма A_c, B_c, C_c:');
disp(A_c);
disp(B_c);
disp(C_c);
disp('Наблюдаемая форма A_o, B_o, C_o:');
disp(A_o);
disp(B_o);
disp(C_o);

y_c = step(ss(A_c, B_c, C_c, 0), t);
y_o = step(ss(A_o, B_o, C_o, 0), t);
fprintf('Управляемая форма: %.3e, наблюдаемая форма: %.3e\n', ...
    max(abs(y_c-y_old)), max(abs(y_o-y_old)));

figure('Color', 'w');
plot(t, y_old, 'LineWidth', 2.5);
hold on;
plot(t, y_c, '--', 'LineWidth', 2);
plot(t, y_o, ':', 'LineWidth', 1.5);
grid on;
xlabel('t, с');
ylabel('y(t)');
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', ...
    'Location', 'southeast');
