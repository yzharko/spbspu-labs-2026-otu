clear; clc; close all;

%% Аналитические вычисления
syms s t K;
K0    = 2.0;
T     = sym(1)/2;
T1    = sym(1)/2;
T2    = sym(2)/5;
T1_ap = sym(1);

names = {'Интегрирующее', 'Дифференцирующее', 'Усилительное', ...
         'Апериодическое 1-го порядка', 'Апериодическое 2-го порядка', ...
         'Колебательное', 'Консервативное', 'Инерционное интегрирующее', ...
         'Реальное дифференцирующее', 'Форсирующее', 'Изодромное'};

% Передаточные функции динамических звеньев
W = {K/s, K*s, K, K/(T*s+1), ...
     K/(T2^2*s^2 + T1_ap*s + 1), K/(T2^2*s^2 + T1*s + 1), ...
     K/(T*s^2+1), K/(s*(T*s+1)), K*s/(T*s+1), K*(T*s+1), K*(T*s+1)/s};

% 1. Единичное ступенчатое воздействие
U_step = laplace(heaviside(t), t, s);
% 4. Импульсное воздействие
U_impulse = laplace(dirac(t), t, s);

h = cell(1, 11);  w = cell(1, 11);
h_reg = cell(1, 11);  w_reg = cell(1, 11);
Hf = cell(1, 11);  Wf = cell(1, 11);
dh = false(1, 11);  dw = false(1, 11);
marks = {'', ' *'};

for i = 1:11
    % 2. Выходной сигнал при ступенчатом воздействии
    Y_step = W{i} * U_step;
    % 3. Переходная функция
    h{i} = ilaplace(Y_step, s, t);
    % 5. Выходной сигнал при импульсном воздействии
    Y_impulse = W{i} * U_impulse;
    % 6. Импульсная переходная функция
    w{i} = ilaplace(Y_impulse, s, t);

    fprintf('%2d. %s\n   h(t) = %s\n   w(t) = %s\n', i, names{i}, char(h{i}), char(w{i}));

    h_reg{i} = subs(subs(h{i}, dirac(1, t), 0), dirac(t), 0);
    w_reg{i} = subs(subs(w{i}, dirac(1, t), 0), dirac(t), 0);
    dh(i) = ~isequal(simplify(h{i} - h_reg{i}), sym(0));
    dw(i) = ~isequal(simplify(w{i} - w_reg{i}), sym(0));

    Hf{i} = matlabFunction(h_reg{i}, 'Vars', [K, t]);
    Wf{i} = matlabFunction(w_reg{i}, 'Vars', [K, t]);
end

%% 7. Построение переходных характеристик
K_values = 1:10;
time = 0:0.01:10;

fig_h = figure('Name', 'Переходные характеристики', 'Position', [50 50 1400 850]);
for i = 1:11
    subplot(4, 3, i); hold on; grid on;
    for k = K_values
        y = Hf{i}(k, time) + zeros(size(time));
        plot(time, y, 'DisplayName', ['K = ', num2str(k)]);
    end
    title([sprintf('%d. %s', i, names{i}), marks{dh(i) + 1}], 'FontSize', 9);
    xlabel('Время t, с');
    ylabel('h(t)');
    hold off;
end
subplot(4, 3, 12); hold on; axis off;
for k = K_values
    plot(NaN, NaN, 'DisplayName', ['K = ', num2str(k)]);
end
legend('show', 'Location', 'west');
sgtitle('Переходные характеристики (* - дельта-слагаемое не показано)');

%% 8. Построение импульсных характеристик
fig_w = figure('Name', 'Импульсные характеристики', 'Position', [50 50 1400 850]);
for i = 1:11
    subplot(4, 3, i); hold on; grid on;
    for k = K_values
        y = Wf{i}(k, time) + zeros(size(time));
        plot(time, y, 'DisplayName', ['K = ', num2str(k)]);
    end
    title([sprintf('%d. %s', i, names{i}), marks{dw(i) + 1}], 'FontSize', 9);
    xlabel('Время t, с');
    ylabel('w(t)');
    hold off;
end
subplot(4, 3, 12); hold on; axis off;
for k = K_values
    plot(NaN, NaN, 'DisplayName', ['K = ', num2str(k)]);
end
legend('show', 'Location', 'west');
sgtitle('Импульсные характеристики (* - дельта-слагаемое не показано)');

%% 9. Проверка с помощью Control System Toolbox
s_tf = tf('s');
Tn = double(T);  T1n = double(T1);  T2n = double(T2);  T1an = double(T1_ap);

% Передаточные функции задаются вручную
Wc = {@(k) k/s_tf, ...
      @(k) k*s_tf, ...
      @(k) tf(k), ...
      @(k) k/(Tn*s_tf + 1), ...
      @(k) k/(T2n^2*s_tf^2 + T1an*s_tf + 1), ...
      @(k) k/(T2n^2*s_tf^2 + T1n*s_tf + 1), ...
      @(k) k/(Tn*s_tf^2 + 1), ...
      @(k) k/(s_tf*(Tn*s_tf + 1)), ...
      @(k) k*s_tf/(Tn*s_tf + 1), ...
      @(k) k*(Tn*s_tf + 1), ...
      @(k) k*(Tn*s_tf + 1)/s_tf};

figure('Name', 'Проверка переходных характеристик', 'Position', [50 50 1400 850]);
for i = 1:11
    subplot(4, 3, i); hold on; grid on;
    if ~isproper(Wc{i}(1))
        text(0.5, 0.5, 'step не применим (степень числителя выше)', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center');
    else
        for k = K_values
            step(Wc{i}(k), time);
        end
    end
    title(sprintf('%d. %s', i, names{i}), 'FontSize', 9);
    xlabel('Время t, с');
    ylabel('Выходной сигнал');
    hold off;
end
sgtitle('Проверка переходных характеристик (step)');

figure('Name', 'Проверка импульсных характеристик', 'Position', [50 50 1400 850]);
for i = 1:11
    subplot(4, 3, i); hold on; grid on;
    if ~isproper(Wc{i}(1))
        text(0.5, 0.5, 'impulse не применим (степень числителя выше)', 'Units', 'normalized', ...
            'HorizontalAlignment', 'center');
    else
        for k = K_values
            impulse(Wc{i}(k), time);
        end
    end
    title(sprintf('%d. %s', i, names{i}), 'FontSize', 9);
    xlabel('Время t, с');
    ylabel('Выходной сигнал');
    hold off;
end
sgtitle('Проверка импульсных характеристик (impulse)');

% Численное сравнение аналитических и модельных характеристик при K = K0
fprintf('\nМаксимальное расхождение (K = %.1f):\n', K0);
for i = 1:11
    if ~isproper(Wc{i}(K0))
        fprintf('%2d. %-30s не причинное звено, проверка не выполняется\n', i, names{i});
        continue;
    end
    yh = Hf{i}(K0, time) + zeros(size(time));
    yw = Wf{i}(K0, time) + zeros(size(time));
    yc_h = step(Wc{i}(K0), time);
    yc_w = impulse(Wc{i}(K0), time);
    fprintf('%2d. %-30s h: %.2e   w: %.2e\n', i, names{i}, ...
        max(abs(yh(:) - yc_h(:))), max(abs(yw(:) - yc_w(:))));
end

%% Задание *: влияние T на апериодическое звено (№4), K = K0
figure('Name', 'Влияние T, звено 4'); hold on; grid on;
fprintf('\nЗвено 4, K = %.1f\n   T      t_95%%, с\n', K0);
for f = [1/5, 1/2, 1, 2, 5]
    Tx = Tn * f;
    Wx = K0 / (Tx*s_tf + 1);
    [y, tt] = step(Wx, 0:0.01:10);
    plot(tt, y, 'DisplayName', sprintf('T = %.2f', Tx));
    info = stepinfo(Wx, 'SettlingTimeThreshold', 0.05);
    fprintf('%6.2f   %6.2f\n', Tx, info.SettlingTime);
end
title('Влияние T на переходную характеристику звена 4');
xlabel('Время t, с'); ylabel('h(t)');
legend('show', 'Location', 'southeast');
hold off;

%% Задание *: влияние T1 на колебательное звено (№6), T2 = const
figure('Name', 'Влияние T1, звено 6'); hold on; grid on;
fprintf('\nЗвено 6, K = %.1f, T2 = %.1f\n   T1     перерегулирование, %%   время затухания, с\n', K0, T2n);
for T1x = [0.5, 0.3, 0.2, 0.1, 0.05]
    Wx = K0 / (T2n^2*s_tf^2 + T1x*s_tf + 1);
    [y, tt] = step(Wx, 0:0.01:40);
    plot(tt, y, 'DisplayName', sprintf('T1 = %.2f', T1x));
    info = stepinfo(Wx);
    fprintf('%5.2f   %10.2f            %10.2f\n', T1x, info.Overshoot, info.SettlingTime);
end
title('Влияние T1 на h(t), звено 6 (T2 = 0.4)');
xlabel('Время t, с'); ylabel('h(t)');
legend('show', 'Location', 'northeast');
hold off;