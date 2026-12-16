clear; close all; clc;

syms s t K
K0 = 1.4;  
T  = 0.5;
T1 = 0.7;
T2 = 0.9;

names = {
    'Интегрирующее', 'Дифференцирующее', 'Усилительное', ...
    'Апериодическое 1-го порядка', 'Апериодическое 2-го порядка ', ...
    'Колебательное', 'Консервативное', 'Инерционное интегрирующее', ...
    'Реальное дифференцирующее', 'Форсирующее 1-го порядка', 'Изодромное'};

% Передаточная функция динамического звена 
W = cell(1, 11);
W{1}  = K/s;
W{2}  = K*s;
W{3}  = K;
W{4}  = K/(T*s + 1);
W{5}  = K/(T2^2*s^2 + T1*s + 1);
W{6}  = K/(T2^2*s^2 + T1*s + 1);
W{7}  = K/(T*s^2 + 1);
W{8}  = K/(s*(T*s + 1));
W{9}  = K*s/(T*s + 1);
W{10} = K*(T*s + 1);
W{11} = K*(T*s + 1)/s;

% Единичное ступенчатое воздействие
U_step    = laplace(heaviside(t), t, s);
% Импульсное воздействие
U_impulse = laplace(dirac(t), t, s);


h = cell(1, 11);
w = cell(1, 11);

for i = 1:11
    % Выходной сигнал ступенчатый
    Y_step    = W{i}*U_step;
    % Выходной сигнал импульсный
    Y_impulse = W{i}*U_impulse;
    h{i} = ilaplace(Y_step, s, t);
    w{i} = ilaplace(Y_impulse, s, t);

    fprintf('\n%d. %s\n', i, names{i});
    fprintf('   W(s) = %s\n', char(W{i}));
    fprintf('   h(t) = %s\n', char(h{i}));
    fprintf('   w(t) = %s\n', char(w{i}));
end

time = 0:0.01:10;

% Ступенчатые графики
figure;
for i = 1:11
    fh = matlabFunction(subs(h{i}, K, K0), 'Vars', t);
    y = fh(time) + 0*time; % Для константы
    

    subplot(3, 4, i);
    plot(time, y);
    grid on;
    title([num2str(i) '. ' names{i}]);
    xlabel('t, c');
    ylabel('h(t)');
end

% Импульсные графики
figure;
for i = 1:11
    fw = matlabFunction(subs(w{i}, K, K0), 'Vars', t);
    y = fw(time) + 0*time; 

    subplot(3, 4, i);
    plot(time, y);
    grid on;
    title([num2str(i) '. ' names{i}]);
    xlabel('t, c');
    ylabel('w(t)');
end

% Проверка через Control System Toolbox
s_tf = tf('s');
fprintf('\nПроверка:\n');

for i = 1:11
    switch i
        case 1,  Wc = K0/s_tf;
        case 2,  Wc = K0*s_tf;
        case 3,  Wc = tf(K0, 1);
        case 4,  Wc = K0/(T*s_tf + 1);
        case 5,  Wc = K0/(T2^2*s_tf^2 + T1*s_tf + 1);
        case 6,  Wc = K0/(T2^2*s_tf^2 + T1*s_tf + 1);
        case 7,  Wc = K0/(T*s_tf^2 + 1);
        case 8,  Wc = K0/(s_tf*(T*s_tf + 1));
        case 9,  Wc = K0*s_tf/(T*s_tf + 1);
        case 10, Wc = K0*(T*s_tf + 1);
        case 11, Wc = K0*(T*s_tf + 1)/s_tf;
    end

    if i == 2 || i == 10
        fprintf('  %2d. несобственная ПФ, проверка пропущена\n', i);
        continue;
    end

    fh = matlabFunction(subs(h{i}, K, K0), 'Vars', t);
    [ys, ts] = step(Wc, time);
    e_step = max(abs(ys(:) - fh(ts)));

    if contains(char(w{i}), 'dirac')
        fprintf('  %2d. ошибка h = %.2e, w содержит дельта-функцию\n', i, e_step);
    else
        fw = matlabFunction(subs(w{i}, K, K0), 'Vars', t);
        [yi, ti] = impulse(Wc, time);
        e_imp = max(abs(yi(:) - fw(ti)));
        fprintf('  %2d. ошибка h = %.2e, w = %.2e\n', i, e_step, e_imp);
    end
end


% Влияние коэффициента K
figure; hold on; grid on;
for Ki = 1:10
    Wc = Ki/(T2^2*s_tf^2 + T1*s_tf + 1);
    [y, t_out] = step(Wc, time);
    plot(t_out, y);
end
title('Колебательное звено при K = 1...10');
xlabel('t, с'); ylabel('h(t)');
legend(compose('K = %d', 1:10), 'Location', 'best');
hold off;


% Влияние T на апериодическое звено 1-го порядка
figure; hold on; grid on;
T_arr = T*[0.2, 0.5, 1, 2, 5];
for Ti = T_arr 
   Wc = K0/(Ti*s_tf + 1);
   [y, t_out] = step(Wc, time);
   plot(t_out, y);
end
title('Апериодическое звено 1-го порядка при разном T');
xlabel('t, с'); ylabel('h(t)');
legend(compose('T = %.2g', T_arr), 'Location', 'best');
hold off;


% Убывание T1 для колебательного звена
figure; hold on; grid on;
T1_arr = T1*[1, 0.75, 0.5, 0.25, 0];
for T1i = T1_arr 
   Wc = K0/(T2^2*s_tf^2 + T1i*s_tf + 1);
   [y, t_out] = step(Wc, time);
   plot(t_out, y);
end
title('Колебательное звено при убывающем T1');
xlabel('t, с'); ylabel('h(t)');
legend(compose('T1 = %.2g', T1_arr), 'Location', 'best');
hold off;
