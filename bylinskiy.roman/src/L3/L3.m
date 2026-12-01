clc;
clear;
close all;

s = tf('s');

K0 = 1.0;
T0 = 0.2;
T1 = 0.4;
T2 = 0.5;
T1_ap = 1.2;

names = {
    '1. Интегрирующее';
    '2. Дифференцирующее';
    '3. Усилительное';
    '4. Апериодическое 1-го пор.';
    '5. Апериодическое 2-го пор.';
    '6. Колебательное';
    '7. Консервативное';
    '8. Инерционное интегрирующее';
    '9. Реальное дифференцирующее';
    '10. Форсирующее 1-го пор.';
    '11. Изодромное'
    };

links = {
    @(K, T) K / s;
    @(K, T) K * s;
    @(K, T) tf(K, 1);
    @(K, T) K / (T*s + 1);
    @(K, T) K / (T2^2*s^2 + T1_ap*s + 1);
    @(K, T) K / (T2^2*s^2 + T1*s + 1);
    @(K, T) K / (T*s^2 + 1);
    @(K, T) K / (s * (T*s + 1));
    @(K, T) (K * s) / (T*s + 1);
    @(K, T) K * (T*s + 1);
    @(K, T) K * (T*s + 1) / s
    };

for i = 1:length(links)
    W = links{i}(K0, T0);

    figure('Name', names{i});
    bode(W); 
    grid on;
    title(['ЛАЧХ и ЛФЧХ: ', names{i}]);

    figure('Name', [names{i}, ' (АФЧХ)']);
    nyquist(W); 
    grid on;
    title(['АФЧХ: ', names{i}]);
end

K_values = [0.5, 1.0, 2.0, 5.0];
T_values = [0.05, 0.1, 0.2, 0.5, 1.0];
study_idx = 1:11;

for idx = study_idx
    WK = cell(1, length(K_values));
    labelsK = cell(1, length(K_values));
    for j = 1:length(K_values)
        WK{j} = links{idx}(K_values(j), T0);
        labelsK{j} = sprintf('K = %.2g', K_values(j));
        fprintf('%s, %s (рад/с): ', names{idx}, labelsK{j});
    end

    figure('Name', [names{idx}, ' - влияние K']);
    bode(WK{:}); 
    grid on; 
    legend(labelsK, 'Location', 'best');
    title([names{idx}, ': влияние K на ЛАЧХ и ЛФЧХ']);

    if ~ismember(idx, [4, 7, 8, 9, 10, 11])
        continue;
    end
    
    WT = cell(1, length(T_values));
    labelsT = cell(1, length(T_values));
    for j = 1:length(T_values)
        WT{j} = links{idx}(K0, T_values(j));
        labelsT{j} = sprintf('T = %.2g', T_values(j));
    end

    figure('Name', [names{idx}, ' - влияние T']);
    bode(WT{:}); 
    grid on; 
    legend(labelsT, 'Location', 'best');
    title([names{idx}, ': влияние T на ЛАЧХ и ЛФЧХ']);
end

for idx = [5, 6]
    if idx == 5
        a0 = T1_ap;
        T1_values = [1.0, 1.2, 1.5, 2.0];
        T2_values = [0.2, 0.3, 0.5, 0.6];
    else
        a0 = T1;
        T1_values = [0.1, 0.2, 0.4, 0.8];
        T2_values = [0.25, 0.4, 0.5, 0.8, 1.0];
    end
    
    WT1 = cell(1, length(T1_values));
    labelsT1 = cell(1, length(T1_values));
    for j = 1:length(T1_values)
        WT1{j} = K0 / (T2^2*s^2 + T1_values(j)*s + 1);
        labelsT1{j} = sprintf('T1 = %.2g', T1_values(j));
    end

    figure; 
    bode(WT1{:}); 
    grid on; 
    legend(labelsT1, 'Location', 'best');
    title([names{idx}, ': влияние T1 на ЛАЧХ и ЛФЧХ']);
    
    WT2 = cell(1, length(T2_values));
    labelsT2 = cell(1, length(T2_values));
    for j = 1:length(T2_values)
        WT2{j} = K0 / (T2_values(j)^2*s^2 + a0*s + 1);
        labelsT2{j} = sprintf('T2 = %.2g', T2_values(j));
    end

    figure; 
    bode(WT2{:}); 
    grid on; 
    legend(labelsT2, 'Location', 'best');
    title([names{idx}, ': влияние T2 на ЛАЧХ и ЛФЧХ']);
end
