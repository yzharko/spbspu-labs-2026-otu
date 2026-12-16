clc;
clear;
close all;

s = tf('s');

K0  = 2.0;
T0  = 0.5;
T1  = 0.5;
T2  = 0.4;
T15 = 1.0;

names = {'Интегрирующее', 'Дифференцирующее', 'Усилительное', ...
         'Апериодическое 1-го порядка', 'Апериодическое 2-го порядка', ...
         'Колебательное', 'Консервативное', 'Инерционное интегрирующее', ...
         'Реальное дифференцирующее', 'Форсирующее', 'Изодромное'};

w = logspace(-2, 2, 2000);

K_values  = [0.5 1 2 3 5];
T_values  = [0.1 0.5 1 2 5];
T1_values = {[0.8 1 1.5 2.5 4], [0.1 0.2 0.3 0.5 0.7]};
T2_values = {[0.1 0.2 0.3 0.4 0.5], [0.3 0.4 0.6 0.8 1.2]};

%% Построение ЛАЧХ, ЛФЧХ и АФЧХ
models = cell(1, 11);
labels = cell(1, 11);
for n = 1:11
    models{n} = {get_link(n, K0, T0, T1, T2, T15)};
    labels{n} = {'исходные параметры'};
end
plot_group('исходные параметры', 1:11, models, labels, names, w);

%% Определяем влияния коэффициентов
% T фиксировано, меняем K
for n = 1:11
    for i = 1:length(K_values)
        models{n}{i} = get_link(n, K_values(i), T0, T1, T2, T15);
        labels{n}{i} = sprintf('K = %.2g', K_values(i));
    end
end
plot_group('влияние K (T фиксировано)', 1:11, models, labels, names, w);

% K фиксировано, меняем T
idx_T = 4:11;
modelsT = cell(1, numel(idx_T));
labelsT = cell(1, numel(idx_T));
for k = 1:numel(idx_T)
    n = idx_T(k);
    if n == 5
        for i = 1:length(T1_values{1})
            T1x = T1_values{1}(i);
            modelsT{k}{i} = get_link(n, K0, T0, T1, T2, T1x);
            labelsT{k}{i} = sprintf('T1 = %.2g (\\zeta = %.2g)', T1x, T1x/(2*T2));
        end
    elseif n == 6
        for i = 1:length(T1_values{2})
            T1x = T1_values{2}(i);
            modelsT{k}{i} = get_link(n, K0, T0, T1x, T2, T15);
            labelsT{k}{i} = sprintf('T1 = %.2g (\\zeta = %.2g)', T1x, T1x/(2*T2));
        end
    else
        for i = 1:length(T_values)
            modelsT{k}{i} = get_link(n, K0, T_values(i), T1, T2, T15);
            labelsT{k}{i} = sprintf('T = %.2g', T_values(i));
        end
    end
end
plot_group('влияние T (K фиксировано)', idx_T, modelsT, labelsT, names, w);

% K и T1 фиксированы, меняем T2
idx_T2 = [5 6];
modelsT2 = cell(1, 2);
labelsT2 = cell(1, 2);
for k = 1:2
    n = idx_T2(k);
    for i = 1:length(T2_values{k})
        T2x = T2_values{k}(i);
        modelsT2{k}{i} = get_link(n, K0, T0, T1, T2x, T15);
        T1fix = T15*(n == 5) + T1*(n == 6);
        labelsT2{k}{i} = sprintf('T2 = %.2g (\\zeta = %.2g)', T2x, T1fix/(2*T2x));
    end
end
plot_group('влияние T2 (звенья 5 и 6)', idx_T2, modelsT2, labelsT2, names, w);

%% Небольшая вспомогательная аналитика
fprintf('\nСопрягающие частоты при K = %.2f:\n', K0);
for i = 1:length(T_values)
    T = T_values(i);
    fprintf('T = %.2f c: звенья 4, 8-11 - omega_c = %.3f рад/с; звено 7 - omega_0 = %.3f рад/с\n', ...
        T, 1/T, 1/sqrt(T));
end

fprintf('\nЗвено 5 (T2 = %.2f): сопрягающие частоты\n', T2);
for T1x = T1_values{1}
    r = sort(abs(roots([T2^2 T1x 1])));
    fprintf('T1 = %.2f: omega_1 = %.3f, omega_2 = %.3f рад/с, omega_2/omega_1 = %.2f\n', ...
        T1x, r(1), r(2), r(2)/r(1));
end

fprintf('\nЗвено 6 (T2 = %.2f): omega_n = 1/T2 = %.3f рад/с\n', T2, 1/T2);
for T1x = T1_values{2}
    zeta = T1x/(2*T2);
    if zeta < 1/sqrt(2)
        fprintf('T1 = %.2f: zeta = %.3f, omega_res = %.3f рад/с, L_max = %.2f дБ\n', ...
            T1x, zeta, sqrt(1 - 2*zeta^2)/T2, 20*log10(K0/(2*zeta*sqrt(1 - zeta^2))));
    else
        fprintf('T1 = %.2f: zeta = %.3f, резонансного пика нет\n', T1x, zeta);
    end
end

fprintf('\nПервое пересечение ЛАЧХ с осью 0 дБ, рад/с (T фиксировано):\n');
fprintf('%-34s', 'K ='); fprintf('%8.2g', K_values); fprintf('\n');
for n = 1:11
    fprintf('%2d. %-30s', n, names{n});
    for i = 1:length(K_values)
        mag = squeeze(bode(get_link(n, K_values(i), T0, T1, T2, T15), w));
        wc = cross0(w, mag);
        if isnan(wc)
            fprintf('%8s', '-');
        else
            fprintf('%8.3f', wc);
        end
    end
    fprintf('\n');
end

function W = get_link(n, K, T, T1, T2, T15)
s = tf('s');
switch n
    case 1,  W = K/s;
    case 2,  W = K*s;
    case 3,  W = tf(K, 1);
    case 4,  W = K/(T*s + 1);
    case 5,  W = K/(T2^2*s^2 + T15*s + 1);
    case 6,  W = K/(T2^2*s^2 + T1*s + 1);
    case 7,  W = K/(T*s^2 + 1);
    case 8,  W = K/(s*(T*s + 1));
    case 9,  W = K*s/(T*s + 1);
    case 10, W = K*(T*s + 1);
    case 11, W = K*(T*s + 1)/s;
end
end

function plot_group(group_name, idx, models, labels, names, w)
kinds = {'ЛАЧХ', 'ЛФЧХ', 'АФЧХ'};
fig = zeros(1, 3);
for p = 1:3
    fig(p) = figure('Name', [kinds{p} ': ' group_name], 'NumberTitle', 'off', ...
        'Position', [50 50 1400 850]);
    sgtitle([kinds{p} ': ' group_name]);
end
rows = ceil(numel(idx)/3);

for k = 1:numel(idx)
    n = idx(k);
    for i = 1:numel(models{k})
        [mag, phase] = bode(models{k}{i}, w);
        [re, im] = nyquist(models{k}{i}, w);
        mag = mag(:);  phase = phase(:);
        re = round(re(:), 8);  im = round(im(:), 8);
        if n == 7
            gap = find(diff(sign(re)) ~= 0) + 1;
            mag(gap) = NaN;  phase(gap) = NaN;  re(gap) = NaN;  im(gap) = NaN;
        end

        figure(fig(1)); subplot(rows, 3, k); hold on; grid on;
        plot(w, 20*log10(mag));
        set(gca, 'XScale', 'log');

        figure(fig(2)); subplot(rows, 3, k); hold on; grid on;
        plot(w, phase);
        set(gca, 'XScale', 'log');

        figure(fig(3)); subplot(rows, 3, k); hold on; grid on;
        h = plot(re, im);
        plot(re(1), im(1), 'o', 'Color', h.Color, 'HandleVisibility', 'off');
    end

    figure(fig(1)); subplot(rows, 3, k);
    title(sprintf('%d. %s', n, names{n}), 'FontSize', 9);
    xlabel('\omega, рад/с'); ylabel('L, дБ');
    figure(fig(2)); subplot(rows, 3, k);
    title(sprintf('%d. %s', n, names{n}), 'FontSize', 9);
    xlabel('\omega, рад/с'); ylabel('\psi, град');
    figure(fig(3)); subplot(rows, 3, k);
    title(sprintf('%d. %s', n, names{n}), 'FontSize', 9);
    xlabel('Re W'); ylabel('Im W');

    if numel(models{k}) > 1
        for p = 1:3
            figure(fig(p)); subplot(rows, 3, k);
            legend(labels{k}, 'Location', 'best', 'FontSize', 6);
        end
    end
end
end

function wc = cross0(w, mag)
mag = mag(:);
idx = find((mag(1:end-1) - 1) .* (mag(2:end) - 1) < 0, 1);
if isempty(idx)
    wc = NaN;
else
    t  = (1 - mag(idx)) / (mag(idx+1) - mag(idx));
    wc = w(idx) * (w(idx+1)/w(idx))^t;
end
end
