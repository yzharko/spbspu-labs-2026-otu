clc;
clear;
close all;

% Базовые параметры
K0   = 1.4;
T0   = 0.5;
T1_0 = 0.7;
T2_0 = 0.9;

names = {
    'Интегрирующее', ...
    'Дифференцирующее', ...
    'Усилительное', ...
    'Апериодическое 1-го порядка', ...
    'Колебательное', ...
    'Консервативное', ...
    'Инерционное интегрирующее', ...
    'Реальное дифференцирующее', ...
    'Форсирующее 1-го порядка', ...
    'Изодромное'};

% коэффициенты
coefs = {
    {'K'}, ...
    {'K'}, ...
    {'K'}, ...
    {'K','T'}, ...
    {'K','T1','T2'}, ...
    {'K','T'}, ...
    {'K','T'}, ...
    {'K','T'}, ...
    {'K','T'}, ...
    {'K','T'}};

w = logspace(-2, 3, 500);

% Основной цикл по звеньям
for idx = 1:10
    W = make_tf(idx, K0, T0, T1_0, T2_0);

    % ЛАЧХ и ЛФЧХ
    figure;
    bode(W, w);
    grid on;
    title(['ЛАЧХ и ЛФЧХ: ' names{idx}], 'Interpreter', 'none');

    % АФЧХ 
    figure;
    nyquist(W, w);
    grid on;
    title(['АФЧХ: ' names{idx}], 'Interpreter', 'none');

    % Влияние коэффициентов 
    for c = 1:numel(coefs{idx})
        coef = coefs{idx}{c};

        switch coef
            case 'K',  vals = [0.5 1 2 3 5];
            case 'T',  vals = [0.1 0.5 1 2 5];
            case 'T1', vals = [0.3 0.5 0.7 1.0 1.5];
            case 'T2', vals = [0.5 0.7 0.9 1.2 1.5];
        end

        systems = cell(1, numel(vals));
        labels  = cell(1, numel(vals));

        for v = 1:numel(vals)
            K  = K0;
            T  = T0;
            T1 = T1_0;
            T2 = T2_0;

            switch coef
                case 'K',  K  = vals(v);
                case 'T',  T  = vals(v);
                case 'T1', T1 = vals(v);
                case 'T2', T2 = vals(v);
            end

            systems{v} = make_tf(idx, K, T, T1, T2);
            labels{v}  = sprintf('%s = %.2g', coef, vals(v));
        end

        % Bode
        figure;
        bode(systems{:}, w);
        grid on;
        legend(labels{:}, 'Location', 'best');
        title(['Влияние ' coef ' на ЛАЧХ/ЛФЧХ: ' names{idx}], 'Interpreter', 'none');

        % Nyquist
        figure;
        nyquist(systems{:}, w);
        grid on;
        legend(labels{:}, 'Location', 'best');
        title(['Влияние ' coef ' на АФЧХ: ' names{idx}], 'Interpreter', 'none');
    end
end

%%передаточная функция звена по номеру
function W = make_tf(idx, K, T, T1, T2)
    s = tf('s');
    switch idx
        case 1,  W = K/s;
        case 2,  W = K*s;
        case 3,  W = tf(K, 1);
        case 4,  W = K/(T*s + 1);
        case 5,  W = K/(T2^2*s^2 + T1*s + 1);
        case 6,  W = K/(T*s^2 + 1);
        case 7,  W = K/(s*(T*s + 1));
        case 8,  W = K*s/(T*s + 1);
        case 9, W = K*(T*s + 1);
        case 10, W = K*(T*s + 1)/s;
    end
end

