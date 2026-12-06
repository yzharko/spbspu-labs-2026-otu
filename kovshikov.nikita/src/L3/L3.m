clc;
clear;
close all;

s = tf('s');
K0 = 3.0;
T0 = 1.0;
T1 = 1.2;
T2 = 1.5;
T1_aperiodic = 3.6;

K_values = [0.5 1 2 3 5];
T_values = [0.1 0.5 1 2 5];

names = {'Интегрирующее', 'Идеальное дифференцирующее', ...
    'Усилительное', 'Апериодическое 1-го порядка', ...
    'Апериодическое 2-го порядка', 'Колебательное', ...
    'Консервативное', 'Инерционное интегрирующее', ...
    'Реальное дифференцирующее', 'Форсирующее 1-го порядка', 'Изодромное'};

for n = 1:numel(names)
    %% Определяем влияния коэффициентов
    % T фиксировано, меняем K
    WK = cell(1, length(K_values));
    labelsK = cell(1, length(K_values));

    for i = 1:length(K_values)
        K = K_values(i);
        WK{i} = makeW(n, s, K, T0, T1, T2, T1_aperiodic);
        labelsK{i} = sprintf('K = %.2g', K);
    end

    figure;
    nyquist(WK{:});
    grid on;
    title([names{n}, ': АФЧХ, изменение K']);
    legend(labelsK, 'Location', 'best');

    figure;
    bode(WK{:});
    grid on;
    title([names{n}, ': ЛАЧХ и ЛФЧХ, изменение K']);
    legend(labelsK, 'Location', 'best');

    % K фиксировано, меняем T
    WT = cell(1, length(T_values));
    labelsT = cell(1, length(T_values));

    for i = 1:length(T_values)
        T = T_values(i);
        WT{i} = makeW(n, s, K0, T, T1, T2, T1_aperiodic);
        labelsT{i} = sprintf('T = %.2g', T);
    end

    figure;
    nyquist(WT{:});
    grid on;
    title([names{n}, ': АФЧХ, изменение T']);
    legend(labelsT, 'Location', 'best');

    figure;
    bode(WT{:});
    grid on;
    title([names{n}, ': ЛАЧХ и ЛФЧХ, изменение T']);
    legend(labelsT, 'Location', 'best');

    %% Небольшая вспомогательная аналитика
    fprintf('\n%s. Частоты при K = %.1f:\n', names{n}, K0);
    switch n
        case {1, 2, 3}
            fprintf('Сопрягающих частот нет. Параметр T в формуле отсутствует.\n');
        case 5
            tau1 = (T1_aperiodic + sqrt(T1_aperiodic^2 - 4*T2^2))/2;
            tau2 = (T1_aperiodic - sqrt(T1_aperiodic^2 - 4*T2^2))/2;
            fprintf('T1 = %.1f с, T2 = %.1f с\n', T1_aperiodic, T2);
            fprintf('Сопрягающие частоты: %.3f и %.3f рад/с\n', 1/tau1, 1/tau2);
            fprintf('При изменении T не меняются: T отсутствует в формуле.\n');
        case 6
            fprintf('T1 = %.1f с, T2 = %.1f с\n', T1, T2);
            fprintf('Сопрягающая (собственная) частота: %.3f рад/с\n', 1/T2);
            fprintf('При изменении T не меняется: T отсутствует в формуле.\n');
        otherwise
            for i = 1:length(T_values)
                T = T_values(i);
                if n == 7
                    omega_c = 1/sqrt(T);
                    fprintf('T = %.1f, резонансная частота = %.3f рад/с\n', T, omega_c);
                else
                    omega_c = 1/T;
                    fprintf('T = %.1f с, omega_c = %.3f рад/с\n', T, omega_c);
                end
            end
    end
end

function W = makeW(n, s, K, T, T1, T2, T1_aperiodic)
    switch n
        case 1
            W = K/s;
        case 2
            W = K*s;
        case 3
            W = tf(K);
        case 4
            W = K/(T*s+1);
        case 5
            W = K/(T2^2*s^2+T1_aperiodic*s+1);
        case 6
            W = K/(T2^2*s^2+T1*s+1);
        case 7
            W = K/(T*s^2+1);
        case 8
            W = K/(s*(T*s+1));
        case 9
            W = K*s/(T*s+1);
        case 10
            W = K*(T*s+1);
        case 11
            W = K*(T*s+1)/s;
    end
end

