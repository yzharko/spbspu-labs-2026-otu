clc;
clear;
close all;

K = 1.6;
T = 0.8;
T1 = 1.0;
T2 = 1.1;
T1a = 2.5;
s = tf('s');

names = {'Интегрирующее', 'Дифференцирующее', 'Усилительное', ...
         'Апериодическое 1-го порядка', 'Апериодическое 2-го порядка', ...
         'Колебательное', 'Консервативное', 'Инерционное интегрирующее', ...
         'Реальное дифференцирующее', 'Форсирующее 1-го порядка', 'Изодромное'};

W = {K/s, K*s, tf(K), K/(T*s + 1), K/(T2^2*s^2 + T1a*s + 1), ...
     K/(T2^2*s^2 + T1*s + 1), K/(T*s^2 + 1), K/(s*(T*s + 1)), ...
     K*s/(T*s + 1), K*(T*s + 1), K*(T*s + 1)/s};

w = logspace(-2, 2, 2000);

gridPlot(W, names, w, 'nyq', 'АФЧХ типовых звеньев');
gridPlot(W, names, w, 'L', 'ЛАЧХ типовых звеньев');
gridPlot(W, names, w, 'phi', 'ЛФЧХ типовых звеньев');

K_values = [0.5 1 1.6 3 5];
K_links = [4 6 8 10];

figure;
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = K_links
    nexttile;
    hold on;
    grid on;
    for k = K_values
        [mag, ~] = bode(W{i}*k/K, w);
        semilogx(w, 20*log10(squeeze(mag)), 'DisplayName', sprintf('K = %.2g', k));
    end
    set(gca, 'XScale', 'log');
    title(names{i}, 'FontSize', 10);
    xlabel('\omega, рад/с');
    ylabel('L, дБ');
    legend('Location', 'best', 'FontSize', 8);
end
for i = [4 6]
    nexttile;
    hold on;
    grid on;
    for k = K_values
        [~, ph] = bode(W{i}*k/K, w);
        semilogx(w, squeeze(ph), 'DisplayName', sprintf('K = %.2g', k));
    end
    set(gca, 'XScale', 'log');
    title(['ЛФЧХ: ' names{i}], 'FontSize', 10);
    xlabel('\omega, рад/с');
    ylabel('\psi, °');
    legend('Location', 'best', 'FontSize', 8);
end
sgtitle('Влияние K на ЛАЧХ и ЛФЧХ');

T_values = [0.2 0.4 0.8 1.6 3.2];
T1_5 = [2.3 2.5 3.0 4.0 5.0];
T2_6 = [0.7 0.9 1.1 1.4 1.8];

cases = {
    'Апериодическое 1-го порядка (T)', @(p) K/(p*s + 1), T_values, 'T';
    'Апериодическое 2-го порядка (T1)', @(p) K/(T2^2*s^2 + p*s + 1), T1_5, 'T1';
    'Колебательное (T2)', @(p) K/(p^2*s^2 + T1*s + 1), T2_6, 'T2';
    'Инерционное интегрирующее (T)', @(p) K/(s*(p*s + 1)), T_values, 'T';
    'Форсирующее 1-го порядка (T)', @(p) K*(p*s + 1), T_values, 'T';
    'Изодромное (T)', @(p) K*(p*s + 1)/s, T_values, 'T';
};

figure;
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = 1:size(cases, 1)
    nexttile;
    hold on;
    grid on;
    for p = cases{j, 3}
        [mag, ~] = bode(cases{j, 2}(p), w);
        semilogx(w, 20*log10(squeeze(mag)), 'DisplayName', sprintf('%s = %.2g', cases{j, 4}, p));
    end
    set(gca, 'XScale', 'log');
    title(cases{j, 1}, 'FontSize', 10);
    xlabel('\omega, рад/с');
    ylabel('L, дБ');
    legend('Location', 'best', 'FontSize', 8);
end
sgtitle('Влияние постоянных времени на ЛАЧХ');

figure;
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = [1 2 3 6]
    nexttile;
    hold on;
    grid on;
    for p = cases{j, 3}
        [~, ph] = bode(cases{j, 2}(p), w);
        semilogx(w, squeeze(ph), 'DisplayName', sprintf('%s = %.2g', cases{j, 4}, p));
    end
    set(gca, 'XScale', 'log');
    title(cases{j, 1}, 'FontSize', 10);
    xlabel('\omega, рад/с');
    ylabel('\psi, °');
    legend('Location', 'best', 'FontSize', 8);
end
sgtitle('Влияние постоянных времени на ЛФЧХ');

function gridPlot(W, names, w, mode, mainTitle)
    figure;
    tiledlayout(3, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    wn = logspace(-2, 2, 2000);
    for i = 1:numel(W)
        nexttile;
        hold on;
        grid on;
        switch mode
            case 'nyq'
                [re, im] = nyquist(W{i}, wn);
                re = squeeze(re);
                im = squeeze(im);
                if i == 1 || i == 2
                    re(:) = 0;
                    xlim([-1 1]);
                    ylim([-20 20]);
                end
                if i == 3
                    plot(re(1), im(1), 'bo', 'MarkerFaceColor', 'b');
                else
                    plot(re, im);
                    plot(re, -im, '--');
                end
                title(sprintf('%d. %s', i, names{i}), 'FontSize', 10);
                xlabel('Re');
                ylabel('Im');
                if i == 3
                    xlim([0 2]);
                    ylim([-1 1]);
                elseif i == 4
                    xlim([-0.5 2]);
                    ylim([-1 1]);
                elseif i == 5
                    xlim([-1 2]);
                    ylim([-1 1]);
                elseif i == 6
                    xlim([-1 2]);
                    ylim([-2 2]);
                elseif i == 7
                    xlim([-3 2]);
                    ylim([-1 1]);
                elseif i == 8
                    xlim([-2 0.5]);
                    ylim([-20 20]);
                elseif i == 9
                    xlim([-0.5 2]);
                    ylim([-1 1]);
                elseif i == 10
                    xlim([0 2]);
                    ylim([-20 20]);
                elseif i == 11
                    xlim([0 2]);
                    ylim([-20 20]);
                end
            case 'L'
                [mag, ~] = bode(W{i}, w);
                semilogx(w, 20*log10(squeeze(mag)));
                set(gca, 'XScale', 'log');
                title(sprintf('%d. %s', i, names{i}), 'FontSize', 10);
                xlabel('\omega, рад/с');
                ylabel('L, дБ');
                ylim([-60 40]);
            case 'phi'
                [~, ph] = bode(W{i}, w);
                semilogx(w, squeeze(ph));
                set(gca, 'XScale', 'log');
                title(sprintf('%d. %s', i, names{i}), 'FontSize', 10);
                xlabel('\omega, рад/с');
                ylabel('\psi, °');
                ylim([-200 100]);
        end
    end
    sgtitle(mainTitle);
end

