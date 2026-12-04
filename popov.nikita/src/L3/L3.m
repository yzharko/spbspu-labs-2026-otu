clc;
clear;
close all;

s = tf('s');
K = 2.8;
T = 0.6;
T1 = 0.6;
T2 = 0.5;
T1_ap = 2*T2;
w = logspace(-2, 2, 1500);
w_time = logspace(-2, 3, 2000);

K_values = [0.5 1 2 2.8 3 5];
T_values = [0.1 0.3 0.6 1.2 3];
T1_5_values = [1 1.2 1.5 2 3];
T2_5_values = [0.1 0.2 0.3 0.4 0.5];
T1_6_values = [0.15 0.3 0.6 0.8 0.9];
T2_6_values = [0.35 0.4 0.5 0.75 1];

W = {
    K/s
    K*s
    tf(K, 1)
    K/(T*s + 1)
    K/(T2^2*s^2 + T1_ap*s + 1)
    K/(T2^2*s^2 + T1*s + 1)
    K/(T*s^2 + 1)
    K/(s*(T*s + 1))
    K*s/(T*s + 1)
    K*(T*s + 1)
    K*(T*s + 1)/s
};

names = {'1. Интегрирующее', '2. Дифференцирующее', '3. Усилительное', ...
    '4. Апериодическое 1-го порядка', '5. Апериодическое 2-го порядка', ...
    '6. Колебательное', '7. Консервативное', '8. Инерционное интегрирующее', ...
    '9. Реальное дифференцирующее', '10. Форсирующее', '11. Изодромное'};

WK = cell(numel(W), numel(K_values));
for n = 1:numel(W)
    for i = 1:numel(K_values)
        WK{n,i} = (K_values(i)/K)*W{n};
    end
end
labelsK = compose('K = %g', K_values);

WT = cell(10, numel(T_values));
for i = 1:numel(T_values)
    t = T_values(i);
    WT{1,i} = K/(t*s + 1);
    WT{2,i} = K/(T2^2*s^2 + T1_5_values(i)*s + 1);
    WT{3,i} = K/(T2_5_values(i)^2*s^2 + T1_ap*s + 1);
    WT{4,i} = K/(T2^2*s^2 + T1_6_values(i)*s + 1);
    WT{5,i} = K/(T2_6_values(i)^2*s^2 + T1*s + 1);
    WT{6,i} = K/(t*s^2 + 1);
    WT{7,i} = K/(s*(t*s + 1));
    WT{8,i} = K*s/(t*s + 1);
    WT{9,i} = K*(t*s + 1);
    WT{10,i} = K*(t*s + 1)/s;
end

numbersT = [4 5 5 6 6 7 8 9 10 11];
paramsT = {'T', 'T1', 'T2', 'T1', 'T2', 'T', 'T', 'T', 'T', 'T'};
valuesT = [T_values; T1_5_values; T2_5_values; T1_6_values; T2_6_values; ...
    repmat(T_values, 5, 1)];

groups = {W, WK, WT};
group_names = {'Исходные параметры', 'Влияние K', 'Влияние T, T1 и T2'};
plot_names = {'ЛАЧХ', 'ЛФЧХ', 'АФЧХ'};

for g = 1:3
    models = groups{g};
    f = 3*(g - 1) + 1;
    freq = w;
    if g == 3
        freq = w_time;
    end

    for j = 1:3
        figure(f + j - 1);
        set(gcf, 'Name', [plot_names{j} ': ' group_names{g}], ...
            'NumberTitle', 'off', 'Position', [50 50 1400 850]);
    end

    for n = 1:size(models, 1)
        number = n;
        name = names{n};
        if g == 3
            number = numbersT(n);
            name = [names{number} ': ' paramsT{n}];
        end

        figure(f); axL = subplot(3, 4, n);
        figure(f+1); axP = subplot(3, 4, n);
        figure(f+2); axN = subplot(3, 4, n);
        for ax = [axL axP axN]
            hold(ax, 'on');
            grid(ax, 'on');
            title(ax, name, 'FontSize', 9);
        end

        colors = lines(size(models, 2));
        for i = 1:size(models, 2)
            [mag, phase] = bode(models{n,i}, freq);
            [re, im] = nyquist(models{n,i}, freq);
            mag = mag(:); phase = phase(:);
            re = re(:); im = im(:);

            switch number
                case {1, 2}
                    re(:) = 0;
                case 7
                    im(:) = 0;
                    phase = -180*(re < 0);
                    gap = find(diff(sign(re)) ~= 0) + 1;
                    re(gap) = NaN;
                    mag(gap) = NaN;
                    phase(gap) = NaN;
                case {10, 11}
                    re(:) = re(1);
            end

            semilogx(axL, freq, 20*log10(mag), 'Color', colors(i,:));
            semilogx(axP, freq, phase, 'Color', colors(i,:));
            if number == 3
                plot(axN, re(1), im(1), 'o', 'Color', colors(i,:), ...
                    'MarkerFaceColor', colors(i,:));
            else
                plot(axN, [re; NaN; re], [im; NaN; -im], 'Color', colors(i,:));
            end
        end

        set([axL axP], 'XScale', 'log', 'XLim', [freq(1) freq(end)]);
        xlabel(axL, 'Частота, рад/с'); ylabel(axL, 'L, дБ');
        xlabel(axP, 'Частота, рад/с'); ylabel(axP, 'Фаза, град');
        xlabel(axN, 'Re W'); ylabel(axN, 'Im W');
        yline(axL, 0, 'k:', 'HandleVisibility', 'off');

        switch number
            case {1, 2}
                xlim(axN, [-1 1]);
            case 3
                xlim(axN, [0 max(K_values)+1]);
                ylim(axN, [-1 1]);
            case {4, 9}
                axis(axN, 'equal');
            case 7
                xlim(axN, [-10 10]);
                ylim(axN, [-1 1]);
            case 8
                ylim(axN, [-10 10]);
        end

        if g == 2 && n == 1
            labels = labelsK;
        elseif g == 3
            labels = compose([paramsT{n} ' = %g'], valuesT(n,:));
        else
            labels = {};
        end
        if ~isempty(labels)
            for ax = [axL axP axN]
                legend(ax, labels, 'Location', 'best', 'FontSize', 7);
            end
        end
    end
end

fprintf('\nВлияние K: сдвиг ЛАЧХ и частоты уровня 0 дБ\n');
fprintf(' K      Сдвиг, дБ     w1, рад/с     w2, рад/с     w4, рад/с\n');
for k = K_values
    w4 = NaN;
    if k > 1
        w4 = sqrt(k^2 - 1)/T;
    end
    fprintf('%4.1f    %+9.4f     %9.4f     %9.4f     %9.4f\n', ...
        k, 20*log10(k/K), k, 1/k, w4);
end
fprintf('NaN - нет пересечения при положительной частоте (при K = 1 для звена 4 w = 0).\n');

fprintf('\nВлияние T: сопрягающие и резонансные частоты\n');
for t = T_values
    fprintf('T = %.2f; w_c = %.4f; w_0 = %.4f рад/с\n', ...
        t, 1/t, 1/sqrt(t));
end
