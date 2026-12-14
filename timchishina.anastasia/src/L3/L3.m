clear;
clc;
close all;

K = 2.8;
T = 0.6;
T1 = 0.6;
T2 = 0.5;
T1a = 1.5;

s = tf('s');
w = logspace(-2, 2, 1000);
K_values = [1.4 2.8 5.6];
T_values = [0.3 0.6 1.2];

figDir = fullfile(fileparts(mfilename('fullpath')), 'fig');
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

fprintf('K = %g, T = %g, T1 = %g, T2 = %g, T1a = %g\n', ...
    K, T, T1, T2, T1a);
fprintf('20 lg K = %.4f дБ\n', 20*log10(K));

names = {'Интегрирующее', 'Идеальное дифференцирующее', ...
    'Усилительное', 'Апериодическое 1-го порядка', ...
    'Апериодическое 2-го порядка', 'Колебательное', ...
    'Консервативное', 'Инерционное интегрирующее', ...
    'Реальное дифференцирующее', 'Форсирующее', 'Изодромное'};

W = {K/s, K*s, tf(K), K/(T*s+1), ...
    K/(T2^2*s^2+T1a*s+1), K/(T2^2*s^2+T1*s+1), ...
    K/(T*s^2+1), K/(s*(T*s+1)), K*s/(T*s+1), ...
    K*(T*s+1), K*(T*s+1)/s};

for i = 1:numel(W)
    fprintf('\n%d. %s\n', i, names{i});
    [mag, phase] = bode(W{i}, 1);
    fprintf('A(1) = %.4f; L(1) = %.4f дБ; фаза(1) = %.2f град\n', ...
        mag, 20*log10(mag), phase);
    fprintf('Исходное пересечение 0 дБ: %s\n', zeroCross(W{i}, w));
    fig = figure('Name', names{i}, 'NumberTitle', 'off', ...
        'Color', 'w', 'Position', [100 100 900 700]);
    drawBode(W(i), w, {}, 2, 2, i == 7);
    subplot(2,2,[3 4]);
    [re, im] = nyquist(W{i}, w);
    re = squeeze(re);
    im = squeeze(im);
    if i == 7
        [~, p] = min(abs(w - 1/sqrt(T)));
        re(p) = NaN;
        im(p) = NaN;
    end
    if i == 3
        plot(K, 0, 'bo', 'MarkerFaceColor', 'b');
    else
        plot(re, im, 'b', re, -im, 'b');
    end
    grid on;
    xlabel('Re');
    ylabel('Im');
    title('АФЧХ');
    if i == 7
        xlim([-20 20]);
        ylim([-1 1]);
    end

    sgtitle(names{i});
    savePlot(fig, figDir, sprintf('base_%02d.png', i));

    models = cell(1,numel(K_values));
    for j = 1:numel(K_values)
        models{j} = W{i} * K_values(j)/K;
        fprintf('K = %g; пересечение 0 дБ: %s\n', ...
            K_values(j), zeroCross(models{j}, w));
    end
    fig = figure('Name', [names{i} ': K'], 'NumberTitle', 'off', ...
        'Color', 'w', 'Position', [100 100 900 700]);
    drawBode(models, w, compose('K = %g', K_values), 2, 1, i == 7);
    sgtitle([names{i} ': K']);
    savePlot(fig, figDir, sprintf('k_%02d.png', i));
end

ids = [4 7 8 9 10 11 5 5 6 6];
parameters = {'T','T','T','T','T','T','T1','T2','T1','T2'};
values = {T_values,T_values,T_values,T_values,T_values,T_values, ...
    [1 1.5 2], [0.3 0.5 0.7], [0.3 0.6 0.9], [0.4 0.5 0.8]};

modelsT = {@(v) K/(v*s+1), @(v) K/(v*s^2+1), ...
    @(v) K/(s*(v*s+1)), @(v) K*s/(v*s+1), ...
    @(v) K*(v*s+1), @(v) K*(v*s+1)/s, ...
    @(v) K/(T2^2*s^2+v*s+1), @(v) K/(v^2*s^2+T1a*s+1), ...
    @(v) K/(T2^2*s^2+v*s+1), @(v) K/(v^2*s^2+T1*s+1)};

for i = 1:numel(ids)
    fprintf('\n%d. %s: %s\n', ids(i), names{ids(i)}, parameters{i});
    v = values{i};
    models = cell(1,numel(v));
    for j = 1:numel(v)
        models{j} = modelsT{i}(v(j));
        fprintf('%s = %g; пересечение 0 дБ: %s\n', ...
            parameters{i}, v(j), zeroCross(models{j}, w));
        switch ids(i)
            case 5
                if strcmp(parameters{i}, 'T1')
                    a = v(j);
                    b = T2;
                else
                    a = T1a;
                    b = v(j);
                end
                tau = [(a+sqrt(a^2-4*b^2))/2, (a-sqrt(a^2-4*b^2))/2];
                wc = 1./tau;
                fprintf('  w1 = %.4f; w2 = %.4f рад/с; ширина = %.4f дек\n', ...
                    wc(1), wc(2), log10(wc(2)/wc(1)));
            case 6
                if strcmp(parameters{i}, 'T1')
                    a = v(j);
                    b = T2;
                else
                    a = T1;
                    b = v(j);
                end
                zeta = a/(2*b);
                wn = 1/b;
                fprintf('  zeta = %.4f; wn = %.4f рад/с\n', zeta, wn);
                if zeta < 1/sqrt(2)
                    wr = wn*sqrt(1-2*zeta^2);
                    Lmax = 20*log10(K/(2*zeta*sqrt(1-zeta^2)));
                    fprintf('  wr = %.4f рад/с; Lmax = %.4f дБ\n', wr, Lmax);
                else
                    fprintf('  Резонансный максимум отсутствует\n');
                end
            case 7
                fprintf('  w0 = %.4f рад/с\n', 1/sqrt(v(j)));
            otherwise
                fprintf('  wc = %.4f рад/с\n', 1/v(j));
        end
    end
    fig = figure('Name', [names{ids(i)} ': ' parameters{i}], ...
        'NumberTitle', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
    drawBode(models, w, compose([parameters{i} ' = %g'], v), 2, 1, ids(i) == 7);
    sgtitle([names{ids(i)} ': ' parameters{i}]);
    savePlot(fig, figDir, sprintf('time_%02d_%s.png', ids(i), parameters{i}));
end

fprintf('\nГрафики сохранены: %s\n', figDir);

function drawBode(models, w, labels, rows, cols, conservative)
    for j = 1:numel(models)
        [mag, phase] = bode(models{j}, w);
        L = 20*log10(squeeze(mag));
        phase = squeeze(phase);
        if conservative
            omega0 = max(abs(imag(pole(models{j}))));
            phase(w < omega0) = 0;
            phase(w > omega0) = -180;
            [~, p] = min(abs(w - omega0));
            L(p) = NaN;
            phase(p) = NaN;
        end
        subplot(rows,cols,1);
        semilogx(w, L, 'LineWidth', 1.2);
        hold on;
        grid on;
        xlabel('Частота, рад/с');
        ylabel('L, дБ');
        title('ЛАЧХ');
        subplot(rows,cols,2);
        semilogx(w, phase, 'LineWidth', 1.2);
        hold on;
        grid on;
        xlabel('Частота, рад/с');
        ylabel('Фаза, град');
        title('ЛФЧХ');
    end
    if ~isempty(labels)
        subplot(rows,cols,1);
        legend(labels, 'Location', 'best');
        subplot(rows,cols,2);
        legend(labels, 'Location', 'best');
    end
end

function result = zeroCross(sys, w)
    mag = bode(sys, w);
    L = 20*log10(squeeze(mag));
    crossings = [];
    for i = 1:numel(w)-1
        if ~isfinite(L(i)) || ~isfinite(L(i+1))
            continue;
        end
        if L(i) == 0
            crossings(end+1) = w(i);
        elseif L(i)*L(i+1) < 0
            crossings(end+1) = fzero(@(x) abs(evalfr(sys, 1i*x))-1, ...
                [w(i) w(i+1)]);
        end
    end
    if L(end) == 0
        crossings(end+1) = w(end);
    end
    if isempty(crossings)
        result = 'нет в исследуемом диапазоне';
    else
        result = [char(strjoin(compose('%.4f', crossings), ', ')) ' рад/с'];
    end
end

function savePlot(fig, figDir, fileName)
    try
        theme(fig, 'light');
    catch
    end
    drawnow;
    exportgraphics(fig, fullfile(figDir, fileName), ...
        'Resolution', 150, 'BackgroundColor', 'white');
end
