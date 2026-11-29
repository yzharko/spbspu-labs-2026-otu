clc;
clear;
close all;

T_val = 0.4;
T1_val = 0.5;
T2_val = 0.7;
T1_5_val = 1.5;
s = tf('s');
k = 0.7
W_name = {"Интегрирующего ", "Дифференцирующего ", "Усилительного ",...
    "Апериодического 1-го порядка ", "Апериодического 2-го порядка ", ...
    "Колебательного ", "Консервативного ", "Инерционного интегрирующего ",...
    "Реального дифференцирующего ", "Форсирующего 1-го порядка ", "Изодромного "};

for j = 1:numel(W_name)    
    %% Определяем влияния коэффициентов
    K_values = [k 0.5 1 2 3 5];
    T_values = [T_val 0.1 0.5 1 2 5];

    % T фиксировано, меняем K
    WK = cell(1, length(K_values));
    labelsK = cell(1, length(K_values));

    for i = 1:length(K_values)
        K = K_values(i);
        WK{i} = getWcheck(j, K, s, T_val, T1_val, T2_val, T1_5_val);;
        labelsK{i} = sprintf('K = %.2g', K);
    end

    figure;
    nyquist(WK{:});
    grid on;
    title('АФЧХ ' + W_name{j} + 'звена. меняем K');
    legend(labelsK, 'Location', 'best');

    figure;
    bode(WK{:});
    grid on;
    title('ЛАЧХ и ЛФЧХ ' + W_name{j} + 'звена. меняем K')
    legend(labelsK, 'Location', 'best');

    % K фиксировано, меняем T
    WT = cell(1, length(T_values));
    labelsT = cell(1, length(T_values));

    for i = 1:length(T_values)
        T = T_values(i);
        WT{i} = getWcheck(j, k, s, T, T1_val, T2_val, T1_5_val);;
        labelsT{i} = sprintf('T = %.2g', T);
    end

    figure;
    nyquist(WT{:});
    grid on;
    title('АФЧХ ' + W_name{j} + 'звена. меняем T');
    legend(labelsT, 'Location', 'best');

    figure;
    bode(WT{:});
    grid on;
    title('ЛАЧХ и ЛФЧХ ' + W_name{j} + 'звена. меняем T')
    legend(labelsT, 'Location', 'best');

    %% Небольшая вспомогательная аналитика
    fprintf('\n ' + W_name{j} + 'звена. Сопрягающие частоты при K = %.2f:\n', k);
    for i = 1:length(T_values)
        T = T_values(i);
        omega_c = 1/T;

        fprintf('T = %.2f c, omega_c = %.3f рад/с\n', ...
            T, omega_c);
    end
end

function W_check = getWcheck(j, k, s, T_val, T1_val, T2_val, T1_5_val)

switch j
    case 1
        W_check = k / s;
    case 2
        W_check = k * s;
    case 3
        W_check = tf(k);
    case 4
        W_check = k / (T_val*s+1);
    case 5
        W_check = k/(T2_val^2*s^2+T1_5_val*s+1);
    case 6
        W_check = k/(T2_val^2*s^2+T1_val*s+1);
    case 7
        W_check = k/(T_val*s^2+1);
    case 8
        W_check = k/(s*(T_val*s+1));
    case 9
        W_check = (k*s)/(T_val*s+1);
    case 10
        W_check = k*(T_val*s+1);
    case 11
        W_check = (k*(T_val*s+1))/s;
end

end

