clc; clear; close all;
s = tf('s');

K0    = 3.8;
T0    = 1.1;
T10   = 1.5;
T20   = 1.6;
T1_50 = 3.2;      

titles = { ...
    '1. Интегрирующее (идеальное)', '2. Дифференцирующее (идеальное)', ...
    '3. Усилительное', '4. Апериодическое 1-го порядка', ...
    '5. Апериодическое 2-го порядка', '6. Колебательное', ...
    '7. Консервативное', '8. Инерционное интегрирующее', ...
    '9. Реальное дифференцирующее', '10. Форсирующее 1-го порядка', '11. Изодромное' };

w = logspace(-2, 2, 800);
W = cell(1, 11);
for i = 1:11
    W{i} = get_link(i, K0, T0, T10, T20, T1_50, s);
end

% 3.1 ЛАЧХ и ЛФЧХ
figure('Name', 'ЛАЧХ и ЛФЧХ всех 11 звеньев', 'Position', [40 40 1500 950], 'Color', 'w');
tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:11
    nexttile;
    [mag, phase] = bode(W{i}, w);
    mag = squeeze(mag); phase = squeeze(phase);
    yyaxis left;  semilogx(w, 20*log10(mag), 'b-', 'LineWidth', 1.3); ylabel('L, дБ');
    yyaxis right; semilogx(w, phase, 'r-', 'LineWidth', 1.3); ylabel('\psi, ^\circ');
    xlabel('\omega, рад/с'); title(titles{i}, 'Interpreter', 'none', 'FontSize', 10);
    grid on; xlim([w(1), w(end)]);
end

nexttile(12); axis off; hold on;
h1 = plot(nan, nan, 'b-', 'LineWidth', 2);
h2 = plot(nan, nan, 'r-', 'LineWidth', 2);
legend([h1 h2], {'ЛАЧХ: L(\omega) = 20 lg A(\omega), дБ (левая ось)', 'ЛФЧХ: \psi(\omega), ^\circ (правая ось)'}, 'Location', 'south', 'FontSize', 11, 'Interpreter', 'tex');
text(0.5, 0.78, 'Обозначения', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
sgtitle('ЛАЧХ и ЛФЧХ типовых динамических звеньев', 'FontSize', 13, 'FontWeight', 'bold');

% 3.2 АФЧХ
figure('Name', 'АФЧХ всех звеньев', 'Position', [60 60 1200 850]);
for i = 1:11
    subplot(3, 4, i);
    try
        nyquist(W{i}, w);
        grid on; title(titles{i}, 'Interpreter', 'none', 'FontSize', 9);
    catch
        plot(K0, 0, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
        grid on; title(titles{i}, 'Interpreter', 'none', 'FontSize', 9);
        text(K0/2, 0.2, sprintf('(%.1f, 0)', K0), 'FontSize', 8);
    end
end
sgtitle('АФЧХ типовых динамических звеньев', 'FontSize', 13, 'FontWeight', 'bold');

plot_variation('T', [0.1, 0.5, 1.1, 2.0, 5.0], false, K0, T0, T10, T20, T1_50, s, w, titles);
plot_variation('K', [0.5, 1.0, 2.0, 3.8, 5.0], true, K0, T0, T10, T20, T1_50, s, w, titles);

function W = get_link(idx, K_val, T_val, T1_val, T2_val, T1_5_val, s)
    switch idx
        case 1,  W = K_val / s;
        case 2,  W = K_val * s;
        case 3,  W = tf(K_val, 1);
        case 4,  W = K_val / (T_val * s + 1);
        case 5,  W = K_val / (T2_val^2 * s^2 + T1_5_val * s + 1);
        case 6,  W = K_val / (T2_val^2 * s^2 + T1_val * s + 1);
        case 7,  W = K_val / (T_val * s^2 + 1);
        case 8,  W = K_val / (s * (T_val * s + 1));
        case 9,  W = (K_val * s) / (T_val * s + 1);
        case 10, W = K_val * (T_val * s + 1);
        case 11, W = (K_val * (T_val * s + 1)) / s;
    end
end

function [T_val, T1_val, T2_val, T1_5_val] = get_T_params(i, T_curr, T1, T2, T1_5)
    T_val = T_curr; T1_val = T1; T2_val = T2; T1_5_val = T1_5;
    if i == 5
        T2_val = T_curr; T1_5_val = max(3.2, 2*T_curr);
    elseif i == 6
        T2_val = T_curr; T1_val = min(1.5, 1.9*T_curr);
    end
end

function plot_variation(param_name, values, is_K, K0, T0, T10, T20, T1_50, s, w, titles)
    colors = lines(length(values));
    labels = arrayfun(@(x) sprintf('%s=%.1f', param_name, x), values, 'UniformOutput', false);

    % ОКНО ЛАЧХ
    figure('Name', ['Влияние ', param_name, ' на ЛАЧХ'], 'Position', [40 40 1500 800], 'Color', 'w');
    tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:11
        nexttile; hold on;
        if ~is_K && (i == 1 || i == 2 || i == 3)
            W_temp = get_link(i, K0, T0, T10, T20, T1_50, s);
            [mag, ~] = bode(W_temp, w); mag = squeeze(mag);
            semilogx(w, 20*log10(mag), 'b-', 'LineWidth', 1.5);
        else
            for j = 1:length(values)
                if is_K
                    W_temp = get_link(i, values(j), T0, T10, T20, T1_50, s);
                else
                    [T_v, T1_v, T2_v, T1_5_v] = get_T_params(i, values(j), T10, T20, T1_50);
                    W_temp = get_link(i, K0, T_v, T1_v, T2_v, T1_5_v, s);
                end
                [mag, ~] = bode(W_temp, w); mag = squeeze(mag);
                semilogx(w, 20*log10(mag), 'Color', colors(j,:), 'LineWidth', 1.2);
            end
        end
        set(gca, 'XScale', 'log'); grid on; yline(0, 'k--', 'LineWidth', 0.5);
        title(titles{i}, 'Interpreter', 'none', 'FontSize', 9);
        xlabel('\omega, рад/с'); ylabel('L, дБ');
    end
    nexttile(12); axis off; hold on;
    for j = 1:length(values), plot(nan, nan, 'Color', colors(j,:), 'LineWidth', 2); end
    legend(labels, 'Location', 'south', 'FontSize', 10);
    text(0.5, 0.8, 'Легенда', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
    sgtitle(['Влияние изменения ', param_name, ' на ЛАЧХ'], 'FontSize', 13, 'FontWeight', 'bold');

    % ─── ОКНО ЛФЧХ ───
    figure('Name', ['Влияние ', param_name, ' на ЛФЧХ'], 'Position', [60 60 1500 800], 'Color', 'w');
    tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:11
        nexttile; hold on;
        if ~is_K && (i == 1 || i == 2 || i == 3)
            W_temp = get_link(i, K0, T0, T10, T20, T1_50, s);
            [~, phase] = bode(W_temp, w); phase = squeeze(phase);
            semilogx(w, phase, 'b-', 'LineWidth', 1.5);
        else
            for j = 1:length(values)
                if is_K
                    W_temp = get_link(i, values(j), T0, T10, T20, T1_50, s);
                else
                    [T_v, T1_v, T2_v, T1_5_v] = get_T_params(i, values(j), T10, T20, T1_50);
                    W_temp = get_link(i, K0, T_v, T1_v, T2_v, T1_5_v, s);
                end
                [~, phase] = bode(W_temp, w); phase = squeeze(phase);
                semilogx(w, phase, 'Color', colors(j,:), 'LineWidth', 1.2);
            end
        end
        set(gca, 'XScale', 'log'); grid on;
        title(titles{i}, 'Interpreter', 'none', 'FontSize', 9);
        xlabel('\omega, рад/с'); ylabel('\psi, ^\circ');
    end
    nexttile(12); axis off; hold on;
    for j = 1:length(values), plot(nan, nan, 'Color', colors(j,:), 'LineWidth', 2); end
    legend(labels, 'Location', 'south', 'FontSize', 10);
    text(0.5, 0.8, 'Легенда', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
    sgtitle(['Влияние изменения ', param_name, ' на ЛФЧХ'], 'FontSize', 13, 'FontWeight', 'bold');
end

