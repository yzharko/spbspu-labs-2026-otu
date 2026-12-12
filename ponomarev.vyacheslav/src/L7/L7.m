
clear;
clc;
close all;

% ЛР №7, вариант 7
A = [1 -15;
     0.5 -2];
B = [2; 0];
C = [0.5 1];
M = [2 3;
     0 5];

% 1. Замена базиса
A_new = M \ A * M;
B_new = M \ B;
C_new = C * M;

disp('Матрицы в новом базисе:');
disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);

% 2. Передаточная функция
syms s
W = simplify(C * inv(s*eye(2) - A) * B);

disp('W(s) аналитически:');
disp(W);

[num, den] = ss2tf(A, B, C, 0);
G_tf = tf(num, den);

disp('W(s) через ss2tf:');
disp(G_tf);

% 3. Три модели системы
G1 = ss(A, B, C, 0);
G2 = ss(A_new, B_new, C_new, 0);

t = 0:0.01:15;

y1 = step(G1, t);
y2 = step(G2, t);
y3 = step(G_tf, t);

figure('Color', 'w');
plot(t, y1, 'r-', 'LineWidth', 2);
hold on;
plot(t, y2, 'b--', 'LineWidth', 1.5);
plot(t, y3, 'g:', 'LineWidth', 2);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Сравнение трёх моделей системы');
legend('Исходная модель', 'Новый базис', ...
       'Передаточная функция', 'Location', 'best', ...
       'Color', 'white', 'TextColor', 'black');

fprintf('Разница исходной модели и нового базиса: %.2e\n', ...
    max(abs(y1 - y2)));
fprintf('Разница исходной модели и W(s): %.2e\n\n', ...
    max(abs(y1 - y3)));

% 4. Управляемость и наблюдаемость
U = ctrb(A, B);
N = obsv(A, C);

disp('Матрица управляемости:');
disp(U);
fprintf('Ранг управляемости = %d\n\n', rank(U));

disp('Матрица наблюдаемости:');
disp(N);
fprintf('Ранг наблюдаемости = %d\n\n', rank(N));

% 5. Канонические формы
Ac = [0 1;
      -den(3) -den(2)];
Bc = [0; 1];
Cc = [num(end) num(end-1)];

Ao = Ac';
Bo = Cc';
Co = Bc';

disp('Каноническая управляемая форма:');
disp('A ='); disp(Ac);
disp('B ='); disp(Bc);
disp('C ='); disp(Cc);

disp('Каноническая наблюдаемая форма:');
disp('A ='); disp(Ao);
disp('B ='); disp(Bo);
disp('C ='); disp(Co);

G_ctrl = ss(Ac, Bc, Cc, 0);
G_obs = ss(Ao, Bo, Co, 0);

y_ctrl = step(G_ctrl, t);
y_obs = step(G_obs, t);

figure('Color', 'w');
plot(t, y1, 'r-', 'LineWidth', 2);
hold on;
plot(t, y_ctrl, 'b--', 'LineWidth', 1.5);
plot(t, y_obs, 'g:', 'LineWidth', 2);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Сравнение канонических форм');
legend('Исходная модель', 'Управляемая форма', ...
       'Наблюдаемая форма', 'Location', 'best', ...
       'Color', 'white', 'TextColor', 'black');

% 6. Сохранение графиков
outputDir = fullfile(fileparts(mfilename('fullpath')), 'plots');
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

figure(1);
exportgraphics(gcf, fullfile(outputDir, '01_models.png'), 'Resolution', 180);

figure(2);
exportgraphics(gcf, fullfile(outputDir, '02_canonical.png'), 'Resolution', 180);

fprintf('Графики сохранены в: %s\n', outputDir);
