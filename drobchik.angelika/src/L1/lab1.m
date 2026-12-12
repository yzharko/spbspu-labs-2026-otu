clear; clc; close all;

K  = 3.8;
T  = 1.1;
T1 = 1.5;
T2 = 1.6;
T1_5 = 3.2;      % T1 >= 2*T2
eps_val = 0.001;
time = 0:0.01:30; 

W{1}  = tf(K, [1 0]);                 names{1}  = '1. Интегрирующее';
W{2}  = tf([K 0], [eps_val 1]);       names{2}  = '2. Дифференцирующее (идеал.)';
W{3}  = tf(K, 1);                     names{3}  = '3. Усилительное';
W{4}  = tf(K, [T 1]);                 names{4}  = '4. Апериодическое 1-го пор.';
W{5}  = tf(K, [T2^2, T1_5, 1]);       names{5}  = '5. Апериодическое 2-го пор.';
W{6}  = tf(K, [T2^2, T1, 1]);         names{6}  = '6. Колебательное';
W{7}  = tf(K, [T, 0, 1]);             names{7}  = '7. Консервативное';
W{8}  = tf(K, [T, 1, 0]);             names{8}  = '8. Инерционное интегрирующее';
W{9}  = tf([K 0], [T 1]);             names{9}  = '9. Реальное дифференцирующее';
W{10} = tf([K*T K], [eps_val 1]);     names{10} = '10. Форсирующее 1-го пор.';
W{11} = tf([K*T K], [1 0]);           names{11} = '11. Изодромное';

length_of_w = length(names);

syms s_chk t_chk;
W_sym_list = [
    K / s_chk;                                    
    (K * s_chk) / (eps_val * s_chk + 1);         
    K;                                            
    K / (T * s_chk + 1);                          
    K / (T2^2 * s_chk^2 + T1_5 * s_chk + 1);      
    K / (T2^2 * s_chk^2 + T1 * s_chk + 1);        
    K / (T * s_chk^2 + 1);                        
    K / (s_chk * (T * s_chk + 1));                
    (K * s_chk) / (T * s_chk + 1);                
    (K * T * s_chk + K) / (eps_val * s_chk + 1);  
    (K * T * s_chk + K) / s_chk                   
];

% Массивы для хранения данных
h_anal_data = cell(1, length_of_w);
w_anal_data = cell(1, length_of_w);
h_num_data  = cell(1, length_of_w);
w_num_data  = cell(1, length_of_w);

fig_h_our = figure('Name', 'h(t)');
fig_w_our = figure('Name', 'w(t)');

% расчет h(t)
for idx = 1:length_of_w
    Y_sym = W_sym_list(idx) / s_chk; 
    h_func_sym = ilaplace(Y_sym, s_chk, t_chk);
    h_func_num = matlabFunction(h_func_sym, 'Vars', t_chk);
    y_anal = h_func_num(time);
    if isscalar(y_anal), y_anal = repmat(y_anal, size(time)); end
    h_anal_data{idx} = y_anal; % для проверки
    
    figure(fig_h_our); subplot(4,3,idx);
    plot(time, y_anal, 'b-', 'LineWidth', 1);
    title(names{idx}, 'FontSize', 9); grid on; xlabel('t'); ylabel('h(t)');
    if idx == 2 || idx == 10, ylim([0 10]); end 

    % расчет w(t)
    w_func_sym = ilaplace(W_sym_list(idx), s_chk, t_chk);
    w_func_num = matlabFunction(w_func_sym, 'Vars', t_chk);
    w_anal = w_func_num(time);
    if isscalar(w_anal), w_anal = repmat(w_anal, size(time)); end
    w_anal_data{idx} = w_anal;
    
    figure(fig_w_our); subplot(4,3,idx);
    plot(time, w_anal, 'b-', 'LineWidth', 1);
    title(names{idx}, 'FontSize', 9); grid on; xlabel('t'); ylabel('w(t)');
    if idx == 2 || idx == 3 || idx == 9 || idx == 10 || idx == 11, ylim([-10 10]); end
end
sgtitle(fig_h_our, 'h(t)');
sgtitle(fig_w_our, 'w(t)');

fig_h_check = figure('Name', 'Проверка h(t)');
fig_w_check = figure('Name', 'Проверка w(t)');

% Проверка
for idx = 1:length_of_w
    % расчет h(t)
    [y_num, ~] = step(W{idx}, time);
    h_num_data{idx} = y_num;
    
    figure(fig_h_check); subplot(4,3,idx);
    plot(time, y_num, 'g-', 'LineWidth', 1);
    title(names{idx}, 'FontSize', 9); grid on; xlabel('t'); ylabel('h(t)');
    if idx == 2 || idx == 10, ylim([0 10]); end 

    [w_num, ~] = impulse(W{idx}, time);
    w_num_data{idx} = w_num;
    
    figure(fig_w_check); subplot(4,3,idx);
    plot(time, w_num, 'g-', 'LineWidth', 1);
    title(names{idx}, 'FontSize', 9); grid on; xlabel('t'); ylabel('w(t)');
    if idx == 2 || idx == 3 || idx == 9 || idx == 10 || idx == 11, ylim([-10 10]); end

    err_h = max(abs(h_anal_data{idx}(:) - h_num_data{idx}(:)));
    err_w = max(abs(w_anal_data{idx}(:) - w_num_data{idx}(:)));
    
    fprintf('Звено №%-2d: Погрешность h(t) = %8.2e | Погрешность w(t) = %8.2e\n', idx, err_h, err_w);
end
sgtitle(fig_h_check, 'Проверка h(t) Control System Toolbox');
sgtitle(fig_w_check, 'Проверка w(t) Control System Toolbox');

% T для звена 4
figure('Name', 'Влияние T на звено №4');
hold on; grid on;
T_factors = [1/5, 1/2, 1, 2, 5];
for f = T_factors
    T_curr = T * f;
    W_temp = tf(K, [T_curr 1]);
    [y, t_out] = step(W_temp, time);
    plot(t_out, y, 'LineWidth', 1.5);
end
title('Апериодическое звено №4: изменение T');
xlabel('Время t, с'); ylabel('h(t)');
legend('T/5 (0.22c)', 'T/2 (0.55c)', 'T (1.1c)', '2T (2.2c)', '5T (5.5c)', 'Location', 'southeast');
hold off;

% T1 звено 6
figure('Name', 'Влияние T1 на звено №6');
hold on; grid on;
T1_values = [1.5, 1.0, 0.5, 0.1];
for t1_val = T1_values
    W_temp = tf(K, [T2^2, t1_val, 1]);
    [y, t_out] = step(W_temp, time);
    plot(t_out, y, 'LineWidth', 1.5);
end
title('Колебательное звено №6: уменьшение T1');
xlabel('Время t, с'); ylabel('h(t)');
legend('T1 = 1.5', 'T1 = 1.0', 'T1 = 0.5', 'T1 = 0.1');
hold off;

