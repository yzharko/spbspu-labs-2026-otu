clear;
clc;
close all;

%% 1. Исходные данные
n = 2;
A  = [1, -15; 1, -3];
B  = [2; 0];
CT = [2; 1];
C  = CT.';
M  = [5, 0; 6, 2];
fprintf('det(M) = %g\n', det(M));

%% 2. Замена базиса
M_inv = inv(M);
A_new = M_inv * A * M;
B_new = M_inv * B;
C_new = C * M;

disp('M^-1 ='); disp(M_inv);
disp('A_new ='); disp(A_new);
disp('B_new ='); disp(B_new);
disp('C_new ='); disp(C_new);
fprintf('tr(A)=%g, tr(A_new)=%g; det(A)=%g, det(A_new)=%g\n\n', ...
    trace(A), trace(A_new), det(A), det(A_new));

%% 3. Переход к передаточной функции
syms s;
sI_A = s * eye(n) - A;
W_sym = simplify(C * inv(sI_A) * B);
fprintf('W(s) аналитически = %s\n', char(W_sym));

[num, den] = ss2tf(A, B, C, 0);
[num_new, den_new] = ss2tf(A_new, B_new, C_new, 0);
W_tf = tf(num, den);
disp('W(s) (tf) ='); disp(W_tf);
fprintf('Передаточная функция новой модели совпадает: %s\n', ...
    mat2str(max(abs([num, den] - [num_new, den_new])) < 1e-9));
fprintf('Полюса: '); disp(roots(den).');
fprintf('W(0) = %.6f\n\n', num(end) / den(end));

%% 4. Моделирование переходного процесса
t = (0:0.01:10).';
sys_old = ss(A, B, C, 0);
sys_new = ss(A_new, B_new, C_new, 0);

y_old = step(sys_old, t);
y_new = step(sys_new, t);
y_tf  = step(W_tf, t);

info = stepinfo(sys_old, 'SettlingTimeThreshold', 0.02);
fprintf('max|y_old - y_new| = %.3e\n', max(abs(y_old - y_new)));
fprintf('max|y_old - y_tf|  = %.3e\n', max(abs(y_old - y_tf)));
fprintf('y_max = %.4f (t = %.4f с), sigma = %.2f %%, t_пп = %.4f с\n\n', ...
    info.Peak, info.PeakTime, info.Overshoot, info.SettlingTime);

create_light_figure('Переходные процессы (3 способа)');
plot(t, y_old, '-', 'Color', [0.85, 0.15, 0.15], 'LineWidth', 3.0); hold on;
plot(t, y_new, '--', 'Color', [0.10, 0.35, 0.85], 'LineWidth', 2.0);
plot(t, y_tf, ':', 'Color', [0.05, 0.60, 0.25], 'LineWidth', 2.2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходной процесс при единичном ступенчатом воздействии');
legend('По исходной модели (A, B, C)', 'По модели в новом базисе', 'По передаточной функции W(s)', ...
    'Location', 'southeast');

%% 5. Управляемость и наблюдаемость (критерий Калмана)
U = ctrb(A, B);
N = obsv(A, C);
disp('U ='); disp(U);
fprintf('det(U) = %g, rank(U) = %d -> система %s\n', ...
    det(U), rank(U), ternary(rank(U) == n, 'управляема', 'НЕ управляема'));
disp('N ='); disp(N);
fprintf('det(N) = %g, rank(N) = %d -> система %s\n\n', ...
    det(N), rank(N), ternary(rank(N) == n, 'наблюдаема', 'НЕ наблюдаема'));

%% 6. Канонические формы
den_n = den / den(1);
num_n = num / den(1);

Ac = [zeros(n - 1, 1), eye(n - 1); -fliplr(den_n(2:end))];
Bc = [zeros(n - 1, 1); 1];
Cc = fliplr(num_n(2:end));

Ao = Ac.';
Bo = Cc.';
Co = Bc.';

disp('A_упр ='); disp(Ac); disp('B_упр ='); disp(Bc); disp('C_упр ='); disp(Cc);
disp('A_наб ='); disp(Ao); disp('B_наб ='); disp(Bo); disp('C_наб ='); disp(Co);

y_c = step(ss(Ac, Bc, Cc, 0), t);
y_o = step(ss(Ao, Bo, Co, 0), t);
fprintf('max|y_old - y_упр| = %.3e\n', max(abs(y_old - y_c)));
fprintf('max|y_old - y_наб| = %.3e\n', max(abs(y_old - y_o)));

create_light_figure('Канонические формы');
plot(t, y_old, '-', 'Color', [0.85, 0.15, 0.15], 'LineWidth', 3.0); hold on;
plot(t, y_c, '--', 'Color', [0.10, 0.35, 0.85], 'LineWidth', 2.0);
plot(t, y_o, ':', 'Color', [0.05, 0.60, 0.25], 'LineWidth', 2.2);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Переходные характеристики: исходная и канонические модели');
legend('Исходная модель', 'Каноническая управляемая', 'Каноническая наблюдаемая', ...
    'Location', 'southeast');

create_light_figure('Сравнение всех моделей');
plot(t, y_old, '-', 'Color', [0.85, 0.15, 0.15], 'LineWidth', 3.2); hold on;
plot(t, y_new, '--', 'Color', [0.10, 0.35, 0.85], 'LineWidth', 2.2);
plot(t, y_tf, ':', 'Color', [0.05, 0.60, 0.25], 'LineWidth', 2.2);
plot(t, y_c, '-.', 'Color', [0.65, 0.15, 0.75], 'LineWidth', 1.6);
plot(t, y_o, 'o', 'Color', [0.15, 0.15, 0.15], 'MarkerIndices', 1:35:numel(t), 'MarkerSize', 4.5, 'LineWidth', 1.1);
grid on; xlabel('t, с'); ylabel('y(t)');
title('Сравнение переходных характеристик всех пяти моделей');
legend('Исходная модель', 'Новый базис', 'W(s)', 'Управляемая форма', 'Наблюдаемая форма', ...
    'Location', 'southeast');

function fig = create_light_figure(fig_name)
    fig = figure('Name', fig_name);
    if isprop(fig, 'Theme')
        fig.Theme = 'light';
    end
    fig.Color = 'w';
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
