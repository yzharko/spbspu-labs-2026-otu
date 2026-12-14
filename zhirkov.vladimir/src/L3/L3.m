clc;
clear;
close all;

s = tf('s');

K0 = 1;
T  = 0.2;
T1 = 0.4;
T2 = 0.5;
T1_aper = 1.25;

names = {'Интегрирующее'; 'Дифференцирующее'; 'Усилительное'; ...
    'Апериодическое 1-го порядка'; 'Апериодическое 2-го порядка'; ...
    'Колебательное'; 'Консервативное'; 'Инерционное интегрирующее'; ...
    'Реальное дифференцирующее'; 'Форсирующее 1-го порядка'; 'Изодромное'};

W = { K0/s
    K0*s
    tf(K0)
    K0/(T*s + 1)
    K0/(T2^2*s^2 + T1_aper*s + 1)
    K0/(T2^2*s^2 + T1*s + 1)
    K0/(T*s^2 + 1)
    K0/(s*(T*s + 1))
    K0*s/(T*s + 1)
    K0*(T*s + 1)
    K0*(T*s + 1)/s };

w  = logspace(-2, 3, 1000);
w0 = 1/sqrt(T);
w7 = w(abs(w - w0) > 0.05);

opts = bodeoptions;
opts.Grid = 'on';

%% Построение АФЧХ, ЛАЧХ и ЛФЧХ (по два звена в окне)
for p = 1:2:numel(W)
    fig = figure('Color', 'w', 'Position', [50 50 1400 800]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 0:1
        i = p + k;
        if i > numel(W), break; end
        wi = w;
        if i == 7, wi = w7; end

        if i == 3
            np = nyquistplot(tl, W{i}, 'o', wi);
        else
            np = nyquistplot(tl, W{i}, wi);
        end
        np.Layout.Tile = 2*k + 1;
        np.Title.String = sprintf('АФЧХ: %d. %s', i, names{i});

        bp = bodeplot(tl, W{i}, wi, opts);
        bp.Layout.Tile = 2*k + 2;
        bp.Title.String = sprintf('ЛАЧХ и ЛФЧХ: %d. %s', i, names{i});
    end
end
%% Влияние коэффициентов K и T (апериодическое звено)
K_values = [0.5 1 2 5];
T_values = T * [1/5 1/2 1 2 5];

WK = cell(1, numel(K_values));
labelsK = cell(1, numel(K_values));
for i = 1:numel(K_values)
    WK{i} = K_values(i)/(T*s + 1);
    labelsK{i} = sprintf('K = %g', K_values(i));
end

WT = cell(1, numel(T_values));
labelsT = cell(1, numel(T_values));
for i = 1:numel(T_values)
    WT{i} = K0/(T_values(i)*s + 1);
    labelsT{i} = sprintf('T = %g', T_values(i));
end

fig = figure('Color', 'w', 'Position', [50 50 1400 800]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

np = nyquistplot(tl, WK{:}, w);
np.Layout.Tile = 1;
np.Title.String = 'АФЧХ: T = 0.2, меняем K';
bp = bodeplot(tl, WK{:}, w, opts);
bp.Layout.Tile = 2;
bp.Title.String = 'ЛАЧХ и ЛФЧХ: T = 0.2, меняем K';

np = nyquistplot(tl, WT{:}, w);
np.Layout.Tile = 3;
np.Title.String = 'АФЧХ: K = 1, меняем T';
bp = bodeplot(tl, WT{:}, w, opts);
bp.Layout.Tile = 4;
bp.Title.String = 'ЛАЧХ и ЛФЧХ: K = 1, меняем T';

legend(np.Parent.Children(1), labelsT);

fprintf('\nВлияние K (T = %.2f):\n', T);
for i = 1:numel(K_values)
    fprintf('K = %4.1f   L(0) = 20lg K = %6.2f дБ\n', K_values(i), 20*log10(K_values(i)));
end

fprintf('\nСопрягающие частоты (K = %.1f):\n', K0);
for i = 1:numel(T_values)
    fprintf('T = %5.2f c   omega_c = 1/T = %6.2f рад/с\n', T_values(i), 1/T_values(i));
end

