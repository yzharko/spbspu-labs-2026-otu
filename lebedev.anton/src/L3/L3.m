clc;
clear;
close all;

s = tf('s');

K0 = 4.0;
T0 = 1.5;
T1 = 1.6;
T2 = 2.0;
W = links(s, K0, T0, T1, T2);
w = logspace(-2, 2, 1000);

names = {'1. Интегрирующее', '2. Дифференцирующее', '3. Усилительное', ...
    '4. Апериодическое 1-го порядка', '5. Апериодическое 2-го порядка', ...
    '6. Колебательное', '7. Консервативное', '8. Инерционное интегрирующее', ...
    '9. Реальное дифференцирующее', '10. Форсирующее', '11. Изодромное'};

%% АФЧХ
figure('Name', 'АФЧХ всех звеньев', 'Position', [50 50 1400 900]);
layout = tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(layout, 'АФЧХ типовых динамических звеньев');

for i = 1:length(W)
    [real_part, imaginary_part] = nyquist(W{i}, w);
    real_part = squeeze(real_part);
    imaginary_part = squeeze(imaginary_part);

    nexttile;

    if i == 3
        plot(real_part(1), imaginary_part(1), 'o', ...
            'MarkerFaceColor', 'auto', 'LineWidth', 1.2);
    else
        if i == 7
            resonance = 1/sqrt(T0);
            resonance_index = find(w > resonance, 1);
            real_part(resonance_index) = NaN;
            imaginary_part(resonance_index) = NaN;
        end

        plot(real_part, imaginary_part, 'LineWidth', 1.2);
        hold on;
        plot(real_part, -imaginary_part, 'r--', 'LineWidth', 1.0);
    end

    if i == 1 || i == 2
        xlim([-1 1]);
    elseif i == 7
        xlim([-5*K0 5*K0]);
        ylim([-K0 K0]);
    elseif i == 10 || i == 11
        xlim([0 2*max(abs(real_part))]);
    elseif i ~= 8
        axis equal;
    end

    grid on;
    xlabel('Re W(j\omega)');
    ylabel('Im W(j\omega)');
    title(names{i});
end

%% ЛАЧХ и ЛФЧХ
plot_bode(W, w, names, 1:11, 'ЛАЧХ', false, {}, 1/sqrt(T0));
plot_bode(W, w, names, 1:11, 'ЛФЧХ', true, {}, 1/sqrt(T0));

%% K фиксировано, меняем постоянные времени
T_scale = [0.5 1 2];
T_values = T0*T_scale;
WT = cell(length(W), length(T_values));
labelsT = cell(1, length(T_values));
for i = 1:length(T_values)
    T = T_values(i);
    WT(:, i) = links(s, K0, T, T1*T_scale(i), T2*T_scale(i));
    labelsT{i} = sprintf('%.2g T', T_scale(i));
end

plot_bode(WT, w, names, 1:11, 'ЛАЧХ при изменении T', false, labelsT, ...
    1./sqrt(T_values));
plot_bode(WT, w, names, 1:11, 'ЛФЧХ при изменении T', true, labelsT, ...
    1./sqrt(T_values));

%% T фиксировано, меняем K
K_values = [K0/2 K0 K0*2];
WK = cell(length(W), length(K_values));
labelsK = cell(1, length(K_values));
for i = 1:length(K_values)
    K = K_values(i);
    WK(:, i) = links(s, K, T0, T1, T2);
    labelsK{i} = sprintf('K = %.2g', K);
end

plot_bode(WK, w, names, 1:11, 'ЛАЧХ при изменении K', false, labelsK, ...
    ones(size(K_values))/sqrt(T0));

%% Сопрягающие частоты
fprintf('\nСопрягающие частоты при K = %.2f (рад/с)\n', K0);
fprintf('Звенья 1-3: сопрягающих частот нет.\n');
fprintf('Масштаб T    №4, 8-11    №5, 6      №7\n');
for i = 1:length(T_values)
    fprintf('%9.2g %11.3f %9.3f %8.3f\n', T_scale(i), ...
        1/T_values(i), 1/(T2*T_scale(i)), 1/sqrt(T_values(i)));
end

function W = links(s, K, T, T1, T2)
    T1_5 = 2*T2;
    W = {K/s
         K*s
         tf(K)
         K/(T*s + 1)
         K/(T2^2*s^2 + T1_5*s + 1)
         K/(T2^2*s^2 + T1*s + 1)
         K/(T*s^2 + 1)
         K/(s*(T*s + 1))
         K*s/(T*s + 1)
         K*(T*s + 1)
         K*(T*s + 1)/s};
end

function plot_bode(models, w, names, indices, heading, showPhase, labels, resonance)
    figure('Name', heading, 'Units', 'pixels', 'Position', [50 50 1400 900]);
    layout = tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(layout, heading);
    for n = 1:length(indices)
        i = indices(n);
        nexttile(i);
        for j = 1:size(models, 2)
            [mag, phase] = bode(models{i, j}, w);
            if showPhase
                y = squeeze(phase);
                unit = '\phi, град';
            else
                y = 20*log10(squeeze(mag));
                unit = 'L, дБ';
            end
            if i == 7
                y(find(w >= resonance(j), 1)) = NaN;
            end
            semilogx(w, y);
            hold on;
        end
        grid on;
        xlabel('\omega, рад/с');
        ylabel(unit);
        title(names{i});
        if n == 1 && ~isempty(labels)
            legend(labels, 'Location', 'best');
        end
    end
end
