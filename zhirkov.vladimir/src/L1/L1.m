clear; clc; close all;

K0 = 1.0;  T = 0.2;  T1 = 0.4;  T2 = 0.5;
T1_aper = 1.25;

syms s t K

U_step    = laplace(heaviside(t), t, s)
U_impulse = laplace(dirac(t), t, s)

names = {'Интегрирующее'; 'Дифференцирующее'; 'Усилительное'; ...
         'Апериодическое 1-го порядка'; 'Апериодическое 2-го порядка'; ...
         'Колебательное'; 'Консервативное'; 'Инерционное интегрирующее'; ...
         'Реальное дифференцирующее'; 'Форсирующее 1-го порядка'; 'Изодромное'};
W = { K/s
      K*s
      K
      K/(T*s + 1)
      K/(T2^2*s^2 + T1_aper*s + 1)
      K/(T2^2*s^2 + T1*s + 1)
      K/(T*s^2 + 1)
      K/(s*(T*s + 1))
      K*s/(T*s + 1)
      K*(T*s + 1)
      K*(T*s + 1)/s };
N = numel(W);

Y_step = cell(N,1); Y_impulse = cell(N,1); h = cell(N,1); w = cell(N,1);
for i = 1:N
    Y_step{i}    = simplify(W{i} * U_step);
    h{i}         = simplify(ilaplace(Y_step{i}, s, t));
    Y_impulse{i} = simplify(W{i} * U_impulse);
    w{i}         = simplify(ilaplace(Y_impulse{i}, s, t));

    fprintf('\n===== Звено №%d: %s =====\n', i, names{i});
    fprintf('W(s)         = %s\n', char(W{i}));
    fprintf('Y_step(s)    = %s\n', char(Y_step{i}));
    fprintf('h(t)         = %s\n', char(h{i}));
    fprintf('Y_impulse(s) = %s\n', char(Y_impulse{i}));
    fprintf('w(t)         = %s\n', char(w{i}));
end

time     = 0:0.01:6;
K_values = [0.5 1 2 4];
F_all  = {h, w};
labels = {'h', 'w'};
titles = {'Переходные характеристики h(t) при разных K', ...
          'Импульсные характеристики w(t) при разных K'};

for c = 1:2
    F = F_all{c};
    figure('Color', 'w', 'Position', [50 50 1400 950]);
    tl = tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:N
        nexttile; hold on; grid on;
        for k = K_values
            plot(time, regularValues(subs(F{i}, K, k), t, time), 'LineWidth', 1.3);
        end
        d = deltaPart(F{i}, t);
        if ~isequal(d, sym(0))
            if c == 2 && i == 9, pos = [0.45 0.2]; else, pos = [0.03 0.9]; end
            text(pos(1), pos(2), ['+ ' char(d)], 'Units', 'normalized', ...
                 'Interpreter', 'none', 'Color', [0.75 0 0], 'FontSize', 8);
        end
        title(sprintf('%d. %s', i, names{i}), 'FontSize', 9);
        xlabel('t, с'); ylabel([labels{c} '(t)']);
    end
    nexttile; axis off; hold on;
    for k = K_values
        plot(nan, nan, 'LineWidth', 2, 'DisplayName', sprintf('K = %g', k));
    end
    legend('Location', 'west', 'FontSize', 11);
    title(tl, titles{c});
end

s_tf = tf('s');
G = { K0/s_tf
      K0*s_tf
      tf(K0)
      K0/(T*s_tf + 1)
      K0/(T2^2*s_tf^2 + T1_aper*s_tf + 1)
      K0/(T2^2*s_tf^2 + T1*s_tf + 1)
      K0/(T*s_tf^2 + 1)
      K0/(s_tf*(T*s_tf + 1))
      K0*s_tf/(T*s_tf + 1)
      K0*(T*s_tf + 1)
      K0*(T*s_tf + 1)/s_tf };
improper = [2 10];
checked  = setdiff(1:N, improper);
fnames   = {'step', 'impulse'};

fprintf('\n===== Проверка через Control System Toolbox (K = %g) =====\n', K0);
for c = 1:2
    F = F_all{c};
    fprintf('%s(t):\n', labels{c});
    figure('Color', 'w', 'Position', [50 50 1300 900]);
    tl = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = checked
        y_an = regularValues(subs(F{i}, K, K0), t, time);
        if c == 1
            y_num = step(G{i}, time);
        else
            y_num = impulse(G{i}, time);
        end
        y_num = y_num(:).';
        fprintf('  звено %2d (%s): max|аналитика - %s| = %.2e\n', ...
                i, names{i}, fnames{c}, max(abs(y_num - y_an)));
        nexttile; hold on; grid on;
        plot(time, y_an, 'LineWidth', 2.5, 'DisplayName', 'аналитически');
        plot(time, y_num, '--', 'LineWidth', 1.5, 'DisplayName', [fnames{c} '()']);
        title(sprintf('%d. %s', i, names{i}), 'FontSize', 9);
        xlabel('t, с'); ylabel([labels{c} '(t)']);
        legend('Location', 'best', 'FontSize', 7);
    end
    for i = improper
        fprintf('  звено %2d (%s): несобственная ПФ, %s() неприменима\n', ...
                i, names{i}, fnames{c});
    end
    title(tl, ['Проверка: аналитическое решение и ' fnames{c} '()']);
end

T_values = T * [1/5 1/2 1 2 5];
time4    = 0:0.002:4;

fprintf('\n===== Звено №4: влияние T (K = %g) =====\n', K0);
figure('Color', 'w', 'Position', [100 100 900 550]); hold on; grid on;
for Ti = T_values
    G4 = tf(K0, [Ti 1]);
    plot(time4, step(G4, time4), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('T = %g с', Ti));
    info = stepinfo(G4, 'SettlingTimeThreshold', 0.05);
    fprintf('  T = %5.3f с   t_р(5%%) = %6.3f с   t_р/T = %.2f\n', ...
            Ti, info.SettlingTime, info.SettlingTime/Ti);
end
yline(0.95*K0, ':', '0.95K', 'HandleVisibility', 'off');
title('Звено №4 (апериодическое 1-го порядка): h(t) при изменении T');
xlabel('t, с'); ylabel('h(t)'); legend('Location', 'southeast');

T1_values = [0.4 0.2 0.1 0.05];
time6     = 0:0.01:40;

fprintf('\n===== Звено №6: влияние T1 при T2 = %g (K = %g) =====\n', T2, K0);
figure('Color', 'w', 'Position', [100 100 1000 550]); hold on; grid on;
for T1i = T1_values
    G6 = tf(K0, [T2^2 T1i 1]);
    plot(time6, step(G6, time6), 'LineWidth', 1.3, ...
         'DisplayName', sprintf('T1 = %g', T1i));
    info = stepinfo(G6, 'SettlingTimeThreshold', 0.05);
    zeta = T1i / (2*T2);
    fprintf('  T1 = %4.2f   zeta = %5.3f   перерегулирование = %6.2f %%   t_р(5%%) = %6.2f с\n', ...
            T1i, zeta, info.Overshoot, info.SettlingTime);
end
G7 = tf(K0, [T2^2 0 1]);
plot(time6, step(G7, time6), ':', 'Color', [0.4 0.4 0.4], ...
     'DisplayName', 'T1 = 0 (консервативное)');
title(sprintf('Звено №6 (колебательное): h(t) при уменьшении T1, T2 = %g', T2));
xlabel('t, с'); ylabel('h(t)'); legend('Location', 'northeast');

function y = regularValues(expr, t, time)
    expr = subs(expr, dirac(1, t), sym(0));
    expr = subs(expr, dirac(t), sym(0));
    expr = subs(expr, heaviside(t), sym(1));
    f = matlabFunction(expr, 'Vars', t);
    y = double(f(time));
    if isscalar(y), y = y * ones(size(time)); end
    y = reshape(y, size(time));
end

function d = deltaPart(expr, t)
    r = subs(subs(expr, dirac(1, t), sym(0)), dirac(t), sym(0));
    d = simplify(expr - r);
end

