clear; clc; close all;

syms s t
K  = sym(19)/10;
T  = sym(7)/10;
T1 = sym(11)/10;
T2 = sym(13)/10;
T1a = sym(39)/10;

names = {'Интегрирующее', 'Дифференцирующее', 'Усилительное', ...
         'Апериодическое 1-го порядка', 'Апериодическое 2-го порядка', ...
         'Колебательное', 'Консервативное', 'Инерционное интегрирующее', ...
         'Реальное дифференцирующее', 'Форсирующее', 'Изодромное'};

W = {K/s, ...
     K*s, ...
     K, ...
     K/(T*s + 1), ...
     K/(T2^2*s^2 + T1a*s + 1), ...
     K/(T2^2*s^2 + T1*s + 1), ...
     K/(T*s^2 + 1), ...
     K/(s*(T*s + 1)), ...
     K*s/(T*s + 1), ...
     K*(T*s + 1), ...
     K*(T*s + 1)/s};
N = numel(W);

U_step    = laplace(heaviside(t), t, s);
U_impulse = laplace(dirac(t), t, s);

time = 0:0.001:10;
h = cell(1, N);
w = cell(1, N);
stepRegular = cell(1, N);
impulseRegular = cell(1, N);
stepPolynomial = cell(1, N);
impulsePolynomial = cell(1, N);
hValues = zeros(N, numel(time));
wValues = zeros(N, numel(time));
for i = 1:N
    Y_step    = simplify(W{i} * U_step);
    Y_impulse = simplify(W{i} * U_impulse);
    [stepRegular{i}, stepPolynomial{i}] = splitResponse(Y_step, s);
    [impulseRegular{i}, impulsePolynomial{i}] = splitResponse(Y_impulse, s);

    hOrdinary = simplify(ilaplace(stepRegular{i}, s, t));
    wOrdinary = simplify(ilaplace(impulseRegular{i}, s, t));
    h{i} = hOrdinary + ilaplace(stepPolynomial{i}, s, t);
    w{i} = wOrdinary + ilaplace(impulsePolynomial{i}, s, t);
    hValues(i, :) = sampleResponse(hOrdinary, t, time);
    wValues(i, :) = sampleResponse(wOrdinary, t, time);

    fprintf('\n===== Звено %d: %s =====\n', i, names{i});
    fprintf('W(s) = %s\n', char(W{i}));
    fprintf('Y_step(s) = %s\n', char(Y_step));
    fprintf('h(t) = %s\n', char(h{i}));
    fprintf('Y_impulse(s) = %s\n', char(Y_impulse));
    fprintf('w(t) = %s\n', char(w{i}));
    fprintf('LaTeX h(t): %s\n', latex(h{i}));
    fprintf('LaTeX w(t): %s\n', latex(w{i}));
end

gainFactors = [0.5 1 2];
gainValues = double(K) * gainFactors;
stepNotes = repmat({' '}, 1, N);
stepNotes([2 10]) = {'K δ(t)', '+ KT δ(t)'};
impulseNotes = repmat({' '}, 1, N);
impulseNotes([2 3 9 10 11]) = {'K δ′(t)', 'K δ(t)', ...
    '+ (K/T) δ(t)', 'K δ(t) + KT δ′(t)', '+ KT δ(t)'};

drawCharacteristics(time, hValues, names, stepNotes, gainFactors, gainValues, ...
    'h(t)', 'Переходные характеристики', 'fig_step_all.png');
drawCharacteristics(time, wValues, names, impulseNotes, gainFactors, gainValues, ...
    'w(t)', 'Импульсные характеристики', 'fig_impulse_all.png');

fprintf('\n===== ПРОВЕРКА ОБЫЧНЫХ ЧАСТЕЙ =====\n');
fprintf('Импульсные слагаемые указаны в аналитических формулах.\n');
for i = 1:N
    hReference = step(asTransferFunction(s * stepRegular{i}), time);
    wReference = impulse(asTransferFunction(impulseRegular{i}), time);
    err_h = max(abs(hValues(i, :).' - hReference(:)));
    err_w = max(abs(wValues(i, :).' - wReference(:)));
    fprintf('№%2d: h(t) max|err| = %.2e, w(t) max|err| = %.2e\n', i, err_h, err_w);
end

Kn = double(K); Tn = double(T); T2n = double(T2);
s_tf = tf('s');
factors = [1/5 1/2 1 2 5];
aperTime = linspace(0, 5*ceil(Tn*max(factors)), 4001);
figure('Name', 'Звено 4: влияние T'); hold on; grid on;
fprintf('\n===== Звено 4: влияние T (K = %.1f) =====\n', Kn);
for f = factors
    Tk = Tn*f;
    Wk = Kn/(Tk*s_tf + 1);
    y = step(Wk, aperTime);
    plot(aperTime, y, 'LineWidth', 1.5, 'DisplayName', sprintf('T = %.2f с', Tk));
    si = stepinfo(Wk);
    fprintf('T = %.3f: время нарастания = %.3f c, время установления (2%%) = %.3f c\n', ...
            Tk, si.RiseTime, si.SettlingTime);
end
title('Апериодическое звено 1-го порядка: влияние T');
xlabel('Время t, с'); ylabel('h(t)'); legend('show', 'Location', 'southeast');
xlim([0 aperTime(end)]);
hold off;
saveas(gcf, 'fig_star_aper.png');

T1_values = [2.5 1.5 1.1 0.6 0.3 0.1];
oscModels = arrayfun(@(T1k) Kn/(T2n^2*s_tf^2 + T1k*s_tf + 1), ...
    T1_values, 'UniformOutput', false);
oscInfo = cellfun(@stepinfo, oscModels, 'UniformOutput', false);
oscSettling = cellfun(@(info) info.SettlingTime, oscInfo);
oscEnd = 10*ceil(1.1*max([40 oscSettling(isfinite(oscSettling))])/10);
oscTime = linspace(0, oscEnd, 12001);
figure('Name', 'Звено 6: влияние T1'); hold on; grid on;
fprintf('\n===== Звено 6: влияние T1 (T2 = %.1f, K = %.1f) =====\n', T2n, Kn);
for i = 1:numel(T1_values)
    T1k = T1_values(i);
    y = step(oscModels{i}, oscTime);
    plot(oscTime, y, 'LineWidth', 1.2, 'DisplayName', sprintf('T1 = %.1f', T1k));
    si = oscInfo{i};
    fprintf('T1 = %.1f: перерегулирование = %.2f %%, время установления (2%%) = %.2f c\n', ...
            T1k, si.Overshoot, si.SettlingTime);
end
title('Колебательное звено: влияние T1 (T2 фиксировано)');
xlabel('Время t, с'); ylabel('h(t)'); legend('show', 'Location', 'northeast');
xlim([0 oscEnd]); hold off;
saveas(gcf, 'fig_star_osc.png');

function [regular, polynomial] = splitResponse(Y, s)
    [numerator, denominator] = numden(Y);
    [polynomial, remainder] = quorem(numerator, denominator, s);
    regular = simplify(remainder / denominator);
end

function values = sampleResponse(response, t, time)
    evaluate = matlabFunction(response, 'Vars', t);
    initial = double(limit(response, t, 0, 'right'));
    values = [initial, arrayfun(evaluate, time(2:end))];
end

function model = asTransferFunction(rational)
    [numerator, denominator] = numden(simplify(rational));
    model = tf(sym2poly(numerator), sym2poly(denominator));
end

function drawCharacteristics(time, values, names, notes, gainFactors, gainValues, ...
        responseLabel, figureName, filename)
    colors = [0.00 0.36 0.69; 0.85 0.30 0.07; 0.16 0.51 0.23];
    font = 'Times New Roman';
    fig = figure('Name', figureName, 'NumberTitle', 'off', ...
        'Color', 'w', 'Position', [50 50 860 960]);
    layout = tiledlayout(fig, 4, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
    title(layout, figureName, 'FontName', font, 'FontSize', 15, 'Color', 'k');
    for i = 1:numel(names)
        ax = nexttile(layout);
        response = values(i, :).';
        if all(response == 0)
            plot(ax, time, response, 'Color', colors(3, :), 'LineWidth', 1.15);
            ylim(ax, [-1 1]);
            yticks(ax, [-1 0 1]);
        else
            curves = plot(ax, time, response * gainFactors, 'LineWidth', 1.15);
            set(curves, {'Color'}, num2cell(colors, 2));
        end
        set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'FontName', font, ...
            'FontSize', 10, 'GridColor', [0.60 0.60 0.60], 'GridAlpha', 0.20);
        grid(ax, 'on');
        box(ax, 'on');
        xlim(ax, [0 time(end)]);
        xticks(ax, linspace(0, time(end), 3));
        title(ax, sprintf('%d. %s', i, names{i}), 'Color', 'k', 'FontSize', 11);
        subtitle(ax, notes{i}, 'Interpreter', 'none', 'Color', 'k', ...
            'FontSize', 10, 'FontWeight', 'normal');
        xlabel(ax, 't, с', 'Color', 'k');
        ylabel(ax, responseLabel, 'Color', 'k');
    end

    key = nexttile(layout);
    swatches = plot(key, NaN(2, numel(gainValues)), 'LineWidth', 1.4);
    set(swatches, {'Color'}, num2cell(colors, 2));
    axis(key, 'off');
    labels = arrayfun(@(gain) sprintf('K = %.3g', gain), gainValues, 'UniformOutput', false);
    sharedLegend = legend(key, swatches, labels, 'Location', 'northwest', ...
        'Box', 'off', 'FontName', font, 'FontSize', 11, 'TextColor', 'k');
    sharedLegend.Title.String = 'Значения K';
    sharedLegend.Title.Color = 'k';
    exportgraphics(layout, filename, 'Resolution', 220, 'BackgroundColor', 'white');
end
