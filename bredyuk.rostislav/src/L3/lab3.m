clc;
clear;
close all;

s = tf('s');

K = 1.0;
T = 0.2;
T1 = 0.4;
T2 = 0.5;
T1a = 2*T2;

W = {K/s, K*s, tf(K), K/(T*s + 1), K/(T2^2*s^2 + T1a*s + 1), ...
     K/(T2^2*s^2 + T1*s + 1), K/(T*s^2 + 1), K/(s*(T*s + 1)), ...
     K*s/(T*s + 1), K*(T*s + 1), K*(T*s + 1)/s};

names = {'интегрирующее', 'дифференцирующее', 'усилительное', ...
         'апериодическое 1-го порядка', 'апериодическое 2-го порядка', ...
         'колебательное', 'консервативное', 'инерционное интегрирующее', ...
         'реальное дифференцирующее', 'форсирующее 1-го порядка', 'изодромное'};

%% Построение АФЧХ, ЛАЧХ и ЛФЧХ
for i = 1:length(W)
    figure;
    nyquist(W{i});
    grid on;
    title(sprintf('АФЧХ: %d. %s звено', i, names{i}));

    figure;
    bode(W{i});
    grid on;
    title(sprintf('ЛАЧХ и ЛФЧХ: %d. %s звено', i, names{i}));
end

%% Определяем влияния коэффициентов
K_values = [0.5 1 2 3 5];
T_values = [0.1 0.2 0.5 1 2];

labelsK = cell(1, length(K_values));
labelsT = cell(1, length(T_values));
for i = 1:length(K_values)
    labelsK{i} = sprintf('K = %.2g', K_values(i));
    labelsT{i} = sprintf('T = %.2g', T_values(i));
end

% T фиксировано, меняем K
WK1 = cell(1, length(K_values));
WK4 = cell(1, length(K_values));
for i = 1:length(K_values)
    WK1{i} = K_values(i)/s;
    WK4{i} = K_values(i)/(T*s + 1);
end

figure;
bode(WK1{:});
grid on;
legend(labelsK, 'Location', 'best');
title('Интегрирующее звено, влияние K');

figure;
bode(WK4{:});
grid on;
legend(labelsK, 'Location', 'best');
title('Апериодическое звено 1-го порядка, влияние K');

% K фиксировано, меняем T
WT4 = cell(1, length(T_values));
WT8 = cell(1, length(T_values));
WT9 = cell(1, length(T_values));
WT10 = cell(1, length(T_values));
WT11 = cell(1, length(T_values));
for i = 1:length(T_values)
    Ti = T_values(i);
    WT4{i} = K/(Ti*s + 1);
    WT8{i} = K/(s*(Ti*s + 1));
    WT9{i} = K*s/(Ti*s + 1);
    WT10{i} = K*(Ti*s + 1);
    WT11{i} = K*(Ti*s + 1)/s;
end

figure; bode(WT4{:}); grid on; legend(labelsT, 'Location', 'best');
title('Апериодическое звено 1-го порядка, влияние T');
figure; bode(WT8{:}); grid on; legend(labelsT, 'Location', 'best');
title('Инерционное интегрирующее звено, влияние T');
figure; bode(WT9{:}); grid on; legend(labelsT, 'Location', 'best');
title('Реальное дифференцирующее звено, влияние T');
figure; bode(WT10{:}); grid on; legend(labelsT, 'Location', 'best');
title('Форсирующее звено 1-го порядка, влияние T');
figure; bode(WT11{:}); grid on; legend(labelsT, 'Location', 'best');
title('Изодромное звено, влияние T');

% колебательное звено: меняем T1 при T2 = 0.5
T1_values = [1.0 0.7 0.4 0.2 0.05];
WT6 = cell(1, length(T1_values));
labelsT1 = cell(1, length(T1_values));
for i = 1:length(T1_values)
    WT6{i} = K/(T2^2*s^2 + T1_values(i)*s + 1);
    labelsT1{i} = sprintf('T1 = %.2g', T1_values(i));
end

figure;
bode(WT6{:});
grid on;
legend(labelsT1, 'Location', 'best');
title('Колебательное звено, влияние T1');

%% Небольшая вспомогательная аналитика
fprintf('\n20lg(K) = %.2f дБ\n', 20*log10(K));
fprintf('Сопрягающие частоты при K = %.2f:\n', K);
for i = 1:length(T_values)
    fprintf('T = %.2f c, omega_c = %.3f рад/с\n', T_values(i), 1/T_values(i));
end
fprintf('Колебательное звено: omega_0 = %.3f рад/с, dzeta = %.3f\n', 1/T2, T1/(2*T2));
fprintf('Консервативное звено: omega_0 = %.3f рад/с\n', 1/sqrt(T));
