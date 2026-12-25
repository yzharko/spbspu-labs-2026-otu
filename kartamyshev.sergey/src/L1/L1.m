clear; clc; close all
syms s t

K = 2;
T = 0.5;
T1 = 0.5;
T2 = 0.4;
T1_5 = 1.0;

time = 0:0.01:10;
gains = [1 K 4];
zero_curve = zeros(size(time));
styles = {'--', '-', '-.'};

Ts = sym(T, 'r');
T1s = sym(T1, 'r');
T2s = sym(T2, 'r');
T1_5s = sym(T1_5, 'r');

names = {'Идеальное интегрирующее', 'Идеальное дифференцирующее', ...
    'Усилительное', 'Апериодическое первого порядка', ...
    'Апериодическое второго порядка', 'Колебательное', 'Консервативное', ...
    'Инерционное интегрирующее', 'Реальное дифференцирующее', ...
    'Форсирующее первого порядка', 'Изодромное'};

W = {K/s, K*s, sym(K), K/(Ts*s + 1), ...
    K/(T2s^2*s^2 + T1_5s*s + 1), K/(T2s^2*s^2 + T1s*s + 1), ...
    K/(Ts*s^2 + 1), K/(s*(Ts*s + 1)), K*s/(Ts*s + 1), ...
    K*(Ts*s + 1), K*(Ts*s + 1)/s};

D = [0 0 K 0 0 0 0 0 K/T K K*T];
E = [0 K 0 0 0 0 0 0 0 K*T 0];

U_step = laplace(heaviside(t), t, s);
U_impulse = laplace(dirac(t), t, s);
fprintf('Входные сигналы: Uступ = %s, Uимп = %s\n', ...
    char(U_step), char(U_impulse));

for i = 1:numel(W)
    Y_step = simplify(W{i} * U_step);
    Y_impulse = simplify(W{i} * U_impulse);
    h = ilaplace(Y_step, s, t);
    w = ilaplace(Y_impulse, s, t);
    fprintf('\n%d. %s\n', i, names{i});
    fprintf('W(s) = %s\nYступ = %s\nYимп = %s\n', ...
        char(W{i}), char(Y_step), char(Y_impulse));
    fprintf('h(t) = %s\nw(t) = %s\n', char(h), char(w));

    h_regular = ilaplace(simplify(Y_step - E(i)), s, t);
    w_regular = ilaplace(simplify(Y_impulse - D(i) - E(i)*s), s, t);
    h_regular = subs(h_regular, heaviside(t), 1);
    w_regular = subs(w_regular, heaviside(t), 1);
    h_values = double(subs(h_regular, t, time)) + zero_curve;
    w_values = double(subs(w_regular, t, time)) + zero_curve;

    W_proper = simplify(W{i} - D(i) - E(i)*s);
    if isequal(W_proper, sym(0))
        h_check = zero_curve + D(i);
        w_check = zero_curve;
    else
        [numerator, denominator] = numden(W_proper);
        model = tf(sym2poly(numerator), sym2poly(denominator));
        h_check = step(model, time).' + D(i);
        w_check = impulse(model, time).';
    end
    error_h = max(abs(h_values - h_check));
    error_w = max(abs(w_values - w_check));
    fprintf('Максимальная абсолютная ошибка: h %.3g, w %.3g\n', error_h, error_w);
    assert(max(error_h, error_w) < 1e-8, 'Проверьте звено № %d', i);

    figure('Name', sprintf('%d. %s', i, names{i}), 'Color', 'w');
    curves = [h_values; w_values; h_check; w_check];
    titles = {'Переходная характеристика', 'Импульсная характеристика', ...
        'Численная проверка h(t)', 'Численная проверка w(t)'};
    y_labels = {'h(t)', 'w(t)', 'h(t)', 'w(t)'};
    for panel = 1:4
        subplot(2, 2, panel);
        hold on; grid on
        for n = 1:numel(gains)
            plot(time, curves(panel,:)*gains(n)/K, styles{n}, ...
                'LineWidth', 1.4, 'DisplayName', sprintf('K = %g', gains(n)));
        end
        title(titles{panel}); xlabel('Время t, с'); ylabel(y_labels{panel});
        legend('Location', 'best');
    end
end

figure('Name', 'Влияние T на звено №4', 'Color', 'w');
hold on; grid on
fprintf('\nЗвено №4. Время установления в полосе ±2%%\n');
for tau = T * [1/5 1/2 1 2 5]
    response = K * (1 - exp(-time/tau));
    plot(time, response, 'LineWidth', 1.4, 'DisplayName', sprintf('T = %g с', tau));
    fprintf('T = %g с, время установления %.3f с\n', tau, tau*log(50));
end
title('Влияние T на переходную характеристику звена №4');
xlabel('Время t, с'); ylabel('h(t)'); legend('Location', 'best');

long_time = 0:0.01:30;
figure('Name', 'Влияние T1 на звено №6', 'Color', 'w');
hold on; grid on
fprintf('\nЗвено №6. Перерегулирование и оценка времени затухания\n');
for current_T1 = T1 * [1 1/2 1/4 1/10]
    alpha = current_T1/(2*T2^2);
    beta = sqrt(1/T2^2 - alpha^2);
    response = K * (1 - exp(-alpha*long_time) .* ...
        (cos(beta*long_time) + (alpha/beta)*sin(beta*long_time)));
    overshoot = 100 * exp(-pi*alpha/beta);
    settling_bound = log(50 * sqrt(1 + (alpha/beta)^2))/alpha;
    plot(long_time, response, 'LineWidth', 1.4, ...
        'DisplayName', sprintf('T1 = %g с', current_T1));
    fprintf('T1 = %g с, перерегулирование %.2f%%, оценка времени %.3f с\n', ...
        current_T1, overshoot, settling_bound);
end
title(sprintf('Влияние T1 на звено №6 при T2 = %g с', T2));
xlabel('Время t, с'); ylabel('h(t)'); legend('Location', 'best');
