
clc;
clear;
close all;

% Лабораторная работа №3
% Частотные характеристики динамических звеньев

% Светлое оформление
set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesColor', 'w');
set(groot, 'defaultAxesXColor', 'k');
set(groot, 'defaultAxesYColor', 'k');
set(groot, 'defaultTextColor', 'k');
set(groot, 'defaultAxesFontSize', 11);

% Коэффициенты варианта
K = 1.9;
T = 0.7;
T1 = 1.1;
T2 = 1.3;
T1_ap = 3.0;

s = tf('s');
w = logspace(-2, 2, 2000);

% Папка графиков
scriptPath = mfilename('fullpath');
outputDir = fullfile(fileparts(scriptPath), 'plots');

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

% Названия
names = {
    'Интегрирующее';
    'Идеальное дифференцирующее';
    'Усилительное';
    'Апериодическое 1-го порядка';
    'Апериодическое 2-го порядка';
    'Колебательное';
    'Консервативное';
    'Инерционное интегрирующее';
    'Реальное дифференцирующее';
    'Форсирующее 1-го порядка';
    'Изодромное'
};

fileNames = {
    '01_integrating';
    '02_ideal_differentiating';
    '03_gain';
    '04_aperiodic_1st';
    '05_aperiodic_2nd';
    '06_oscillatory';
    '07_conservative';
    '08_inertial_integrating';
    '09_real_differentiating';
    '10_forcing_1st';
    '11_isodromic'
};

% Передаточные функции
W = cell(1, 11);

W{1} = K/s;
W{2} = K*s;
W{3} = tf(K);
W{4} = K/(T*s + 1);
W{5} = K/(T2^2*s^2 + T1_ap*s + 1);
W{6} = K/(T2^2*s^2 + T1*s + 1);
W{7} = K/(T*s^2 + 1);
W{8} = K/(s*(T*s + 1));
W{9} = K*s/(T*s + 1);
W{10} = K*(T*s + 1);
W{11} = K*(T*s + 1)/s;

% Основные характеристики
for i = 1:11

    [mag, phase] = bode(W{i}, w);

    mag = squeeze(mag);
    phase = squeeze(phase);
    L = 20*log10(mag);

    [re, im] = nyquist(W{i}, w);

    re = squeeze(re);
    im = squeeze(im);

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 480]);

    subplot(1, 3, 1);
    semilogx(w, L, 'b', 'LineWidth', 1.8);
    grid on;
    title('ЛАЧХ');
    xlabel('Частота, рад/с');
    ylabel('Амплитуда, дБ');
    set(gca, 'XScale', 'log'); xlim([w(1) w(end)]);

    subplot(1, 3, 2);
    semilogx(w, phase, 'b', 'LineWidth', 1.8);
    grid on;
    title('ЛФЧХ');
    xlabel('Частота, рад/с');
    ylabel('Фаза, град');
    set(gca, 'XScale', 'log'); xlim([w(1) w(end)]);

    subplot(1, 3, 3);

    if i == 3

        % Усилительное звено: одна точка
        plot(K, 0, 'bo', 'MarkerSize', 9, 'MarkerFaceColor', 'b');
        xlim([K-0.5 K+0.5]);
        ylim([-0.5 0.5]);

    elseif i == 7

        % Консервативное звено
        % У частотной характеристики мнимая часть
        % теоретически равна нулю

        omega0 = 1/sqrt(T);

        % Разделяем участки до и после резонанса
        before = w < omega0;
        after = w > omega0;

        hold on;
        plot(re(before), zeros(size(re(before))), 'b', 'LineWidth', 1.8);
        plot(re(after), zeros(size(re(after))), 'b', 'LineWidth', 1.8);
        hold off;

        % Масштаб для просмотра около начала координат
        xlim([-10 10]);
        ylim([-1 1]);

    else

        % АФЧХ для положительных и отрицательных частот
        hold on;
        plot(re, im, 'b', 'LineWidth', 1.8);
        plot(re, -im, 'b', 'LineWidth', 1.8);
        hold off;

        if i == 1 || i == 2
            xlim([-1 1]);
        elseif i == 10
            xlim([K-0.5 K+0.5]);
        elseif i == 11
            xlim([K*T-0.5 K*T+0.5]);
        end

    end

    grid on;
    title('АФЧХ');
    xlabel('Действительная часть');
    ylabel('Мнимая часть');

    sgtitle(sprintf('%d. %s', i, names{i}), 'Color', 'k', 'FontSize', 15);

    ax = findall(fig, 'Type', 'axes');
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    set(ax, 'GridColor', [0.7 0.7 0.7]);

    exportgraphics(fig, fullfile(outputDir, [fileNames{i} '.png']), 'Resolution', 200);
    close(fig);

    fprintf('%d) %s - сохранено\n', i, names{i});
end

% Исследование влияния коэффициента K
K_values = [0.95 1.9 3.8];

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1250 480]);

subplot(1, 2, 1);
hold on;
grid on;

for i = 1:length(K_values)
    currentW = K_values(i)/(T*s + 1);
    [mag, phase] = bode(currentW, w);
    mag = squeeze(mag);
    semilogx(w, 20*log10(mag), 'LineWidth', 1.8);
end

title('Влияние K на ЛАЧХ');
xlabel('Частота, рад/с');
ylabel('Амплитуда, дБ');
set(gca, 'XScale', 'log'); xlim([w(1) w(end)]);
legend('K = 0.95', 'K = 1.90', 'K = 3.80', 'Location', 'best');
hold off;

subplot(1, 2, 2);
hold on;
grid on;

for i = 1:length(K_values)
    currentW = K_values(i)/(T*s + 1);
    [mag, phase] = bode(currentW, w);
    phase = squeeze(phase);
    semilogx(w, phase, 'LineWidth', 1.8);
end

title('Влияние K на ЛФЧХ');
xlabel('Частота, рад/с');
ylabel('Фаза, град');
set(gca, 'XScale', 'log'); xlim([w(1) w(end)]);
legend('K = 0.95', 'K = 1.90', 'K = 3.80', 'Location', 'best');
hold off;

sgtitle('Апериодическое звено: влияние K', 'Color', 'k');

ax = findall(fig, 'Type', 'axes');
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');

exportgraphics(fig, fullfile(outputDir, '12_influence_K.png'), 'Resolution', 200);
close(fig);

fprintf('12) Влияние K - сохранено\n');

% Исследование влияния постоянной времени T
T_values = [0.14 0.35 0.7 1.4 3.5];

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1250 480]);

subplot(1, 2, 1);
hold on;
grid on;

for i = 1:length(T_values)
    currentW = K/(T_values(i)*s + 1);
    [mag, phase] = bode(currentW, w);
    mag = squeeze(mag);
    semilogx(w, 20*log10(mag), 'LineWidth', 1.8);
end

title('Влияние T на ЛАЧХ');
xlabel('Частота, рад/с');
ylabel('Амплитуда, дБ');
set(gca, 'XScale', 'log'); xlim([w(1) w(end)]);
legend('T = 0.14', 'T = 0.35', 'T = 0.70', 'T = 1.40', 'T = 3.50', 'Location', 'best');
hold off;

subplot(1, 2, 2);
hold on;
grid on;

for i = 1:length(T_values)
    currentW = K/(T_values(i)*s + 1);
    [mag, phase] = bode(currentW, w);
    phase = squeeze(phase);
    semilogx(w, phase, 'LineWidth', 1.8);
end

title('Влияние T на ЛФЧХ');
xlabel('Частота, рад/с');
ylabel('Фаза, град');
set(gca, 'XScale', 'log'); xlim([w(1) w(end)]);
legend('T = 0.14', 'T = 0.35', 'T = 0.70', 'T = 1.40', 'T = 3.50', 'Location', 'best');
hold off;

sgtitle('Апериодическое звено: влияние T', 'Color', 'k');

ax = findall(fig, 'Type', 'axes');
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');

exportgraphics(fig, fullfile(outputDir, '13_influence_T.png'), 'Resolution', 200);
close(fig);

fprintf('13) Влияние T - сохранено\n');

% Сопрягающие частоты
fprintf('\nСопрягающие частоты:\n');

for i = 1:length(T_values)
    omega_c = 1/T_values(i);
    fprintf('T = %.2f с, omega_c = %.4f рад/с\n', T_values(i), omega_c);
end

fprintf('\nРезонансная частота консервативного звена:\n');
fprintf('omega0 = %.4f рад/с\n', 1/sqrt(T));

fprintf('\nГотово! Сохранено 13 рисунков.\n');
fprintf('Папка: %s\n', outputDir);


%% Дополнительное задание: влияние коэффициентов

wExtra = logspace(-3, 3, 3000);

K_extra = [0.95 1.9 3.8];
T_extra = [0.35 0.7 1.4];

colors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.48 0.22 0.70];

fprintf('\nДОПОЛНИТЕЛЬНОЕ ЗАДАНИЕ\n');

%% 1. Влияние K на все 11 звеньев

for mode = 1:2

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1600 950]);

    for n = 1:11

        subplot(3, 4, n);
        hold on;

        for j = 1:3

            currentW = (K_extra(j)/K)*W{n};

            [mag, phase] = bode(currentW, wExtra);

            L = 20*log10(squeeze(mag));
            P = squeeze(phase);

            if mode == 1
                semilogx(wExtra, L, 'LineWidth', 1.5, 'Color', colors(j,:));
            else
                semilogx(wExtra, P, 'LineWidth', 1.5, 'Color', colors(j,:));
            end

            if mode == 1
                ids = find(L(1:end-1).*L(2:end) < 0);

                fprintf('Звено %d, K = %.2f: ', n, K_extra(j));

                if isempty(ids)
                    fprintf('пересечений 0 дБ нет\n');
                else
                    for q = ids(:)'
                        x1 = log10(wExtra(q));
                        x2 = log10(wExtra(q+1));
                        xc = x1 - L(q)*(x2-x1)/(L(q+1)-L(q));
                        fprintf('%.4f рад/с  ', 10^xc);
                    end
                    fprintf('\n');
                end
            end

        end

        set(gca, 'XScale', 'log');
        grid on;
        title(sprintf('%d. %s', n, names{n}), 'FontSize', 9);
        xlabel('Частота, рад/с');

        if mode == 1
            ylabel('ЛАЧХ, дБ');
        else
            ylabel('ЛФЧХ, град');
        end

        hold off;

    end

    subplot(3, 4, 12);
    hold on;

    for j = 1:3
        plot(nan, nan, 'LineWidth', 2, 'Color', colors(j,:));
    end

    axis off;
    legend('K = 0.95', 'K = 1.90', 'K = 3.80', 'Location', 'best');

    if mode == 1
        sgtitle('Влияние коэффициента K на ЛАЧХ всех звеньев', 'Color', 'k');
        imageName = '14_K_LACHH.png';
    else
        sgtitle('Влияние коэффициента K на ЛФЧХ всех звеньев', 'Color', 'k');
        imageName = '15_K_LFCHH.png';
    end

    exportgraphics(fig, fullfile(outputDir, imageName), 'Resolution', 200);
    close(fig);

end

%% 2. Влияние T на звенья, содержащие T

T_links = [4 7 8 9 10 11];

for mode = 1:2

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1500 850]);

    for p = 1:length(T_links)

        n = T_links(p);

        subplot(2, 3, p);
        hold on;

        for j = 1:3

            Tv = T_extra(j);

            switch n
                case 4
                    currentW = K/(Tv*s+1);
                case 7
                    currentW = K/(Tv*s^2+1);
                case 8
                    currentW = K/(s*(Tv*s+1));
                case 9
                    currentW = K*s/(Tv*s+1);
                case 10
                    currentW = K*(Tv*s+1);
                case 11
                    currentW = K*(Tv*s+1)/s;
            end

            [mag, phase] = bode(currentW, wExtra);

            if mode == 1
                values = 20*log10(squeeze(mag));
            else
                values = squeeze(phase);
            end

            semilogx(wExtra, values, 'LineWidth', 1.5, 'Color', colors(j,:));

        end

        set(gca, 'XScale', 'log');
        grid on;
        title(sprintf('%d. %s', n, names{n}), 'FontSize', 10);
        xlabel('Частота, рад/с');

        if mode == 1
            ylabel('ЛАЧХ, дБ');
        else
            ylabel('ЛФЧХ, град');
        end

        if p == 1
            legend('T = 0.35', 'T = 0.70', 'T = 1.40', 'Location', 'best');
        end

        hold off;

    end

    if mode == 1
        sgtitle('Влияние T на ЛАЧХ', 'Color', 'k');
        imageName = '16_T_LACHH.png';
    else
        sgtitle('Влияние T на ЛФЧХ', 'Color', 'k');
        imageName = '17_T_LFCHH.png';
    end

    exportgraphics(fig, fullfile(outputDir, imageName), 'Resolution', 200);
    close(fig);

end

%% 3. Влияние T1 и T2 на звенья второго порядка

for mode = 1:2

    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1350 850]);

    for p = 1:4

        subplot(2, 2, p);
        hold on;

        if p == 1
            variants = [2.7 3.0 3.9];
            heading = 'Апериодическое: изменение T1';
        elseif p == 2
            variants = [0.8 1.0 1.3];
            heading = 'Апериодическое: изменение T2';
        elseif p == 3
            variants = [0.55 1.1 2.0];
            heading = 'Колебательное: изменение T1';
        else
            variants = [0.9 1.3 1.6];
            heading = 'Колебательное: изменение T2';
        end

        labels = cell(1, 3);

        for j = 1:3

            v = variants(j);

            if p == 1
                currentW = K/(T2^2*s^2+v*s+1);
                labels{j} = sprintf('T1 = %.2f', v);
            elseif p == 2
                currentW = K/(v^2*s^2+T1_ap*s+1);
                labels{j} = sprintf('T2 = %.2f', v);
            elseif p == 3
                currentW = K/(T2^2*s^2+v*s+1);
                labels{j} = sprintf('T1 = %.2f', v);
            else
                currentW = K/(v^2*s^2+T1*s+1);
                labels{j} = sprintf('T2 = %.2f', v);
            end

            [mag, phase] = bode(currentW, wExtra);

            if mode == 1
                values = 20*log10(squeeze(mag));
            else
                values = squeeze(phase);
            end

            semilogx(wExtra, values, 'LineWidth', 1.5, 'Color', colors(j,:));

        end

        set(gca, 'XScale', 'log');
        grid on;
        title(heading);
        xlabel('Частота, рад/с');

        if mode == 1
            ylabel('ЛАЧХ, дБ');
        else
            ylabel('ЛФЧХ, град');
        end

        legend(labels, 'Location', 'best');
        hold off;

    end

    if mode == 1
        sgtitle('Влияние T1 и T2 на ЛАЧХ звеньев второго порядка', 'Color', 'k');
        imageName = '18_T1_T2_LACHH.png';
    else
        sgtitle('Влияние T1 и T2 на ЛФЧХ звеньев второго порядка', 'Color', 'k');
        imageName = '19_T1_T2_LFCHH.png';
    end

    exportgraphics(fig, fullfile(outputDir, imageName), 'Resolution', 200);
    close(fig);

end

%% Итоговые расчёты

fprintf('\nСопрягающие частоты при изменении T:\n');

for j = 1:length(T_extra)
    Tv = T_extra(j);
    fprintf('T = %.2f: 1/T = %.4f, 1/sqrt(T) = %.4f рад/с\n', Tv, 1/Tv, 1/sqrt(Tv));
end

fprintf('\nДополнительное исследование завершено.\n');
fprintf('Сохранено 6 дополнительных рисунков.\n');
fprintf('Папка: %s\n', outputDir);
