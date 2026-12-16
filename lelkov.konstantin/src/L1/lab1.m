clear; clc; close all;

K  = 2.4;
T  = 0.4;
T1 = 0.8;
T2 = 0.9;

t_grid   = 0:0.01:10;
T1_bound = 2 * T2;
eps_small = 0.001;     

models{1}  = tf(K, [1 0]);                 link_names{1}  = '1. Интегрирующее';
models{2}  = tf([K 0], [eps_small 1]);     link_names{2}  = '2. Идеальное дифференцирующее';
models{3}  = tf(K, 1);                     link_names{3}  = '3. Усилительное';
models{4}  = tf(K, [T 1]);                 link_names{4}  = '4. Апериодическое 1-го порядка';
models{5}  = tf(K, [T2^2, T1_bound, 1]);   link_names{5}  = '5. Апериодическое 2-го порядка';
models{6}  = tf(K, [T2^2, T1, 1]);         link_names{6}  = '6. Колебательное';
models{7}  = tf(K, [T, 0, 1]);             link_names{7}  = '7. Консервативное';
models{8}  = tf(K, [T, 1, 0]);             link_names{8}  = '8. Инерционное интегрирующее';
models{9}  = tf([K 0], [T 1]);             link_names{9}  = '9. Реальное дифференцирующее';
models{10} = tf([K*T K], [eps_small 1]);   link_names{10} = '10. Форсирующее 1-го порядка';
models{11} = tf([K*T K], [1 0]);           link_names{11} = '11. Изодромное';

n_links = numel(models);

figure('Name', 'Переходные характеристики h(t)', 'Position', [100, 100, 1300, 900]);
for n = 1:n_links
    subplot(4, 3, n);
    step(models{n}, t_grid);
    if ismember(n, [2 10])
        ylim([0 5]);
    end
    title(link_names{n}, 'FontSize', 9, 'FontWeight', 'bold');
    xlabel('t, c'); ylabel('h(t)'); grid on;
end
sgtitle('Переходные характеристики всех звеньев', 'FontSize', 14, 'FontWeight', 'bold');

figure('Name', 'Импульсные характеристики w(t)', 'Position', [150, 150, 1300, 900]);
for n = 1:n_links
    subplot(4, 3, n);
    impulse(models{n}, t_grid);
    if ismember(n, [2 10])
        ylim([-5 5]);
    end
    title(link_names{n}, 'FontSize', 9, 'FontWeight', 'bold');
    xlabel('t, c'); ylabel('w(t)'); grid on;
end
sgtitle('Импульсные характеристики всех звеньев', 'FontSize', 14, 'FontWeight', 'bold');

figure('Name', 'Задание * : Исследование T для звена №4');
hold on; grid on;

T_mult = [1/5, 1/2, 1, 2, 5];
for kT = T_mult
    T_new  = T * kT;
    sys_new = tf(K, [T_new 1]);
    step(sys_new, t_grid);
end

title('Апериодическое звено №4: изменение T в 2 и 5 раз');
xlabel('Время t, с'); ylabel('h(t)');
legend('T/5 (0.08c)', 'T/2 (0.2c)', 'T (0.4c)', '2T (0.8c)', '5T (2.0c)');
hold off;

figure('Name', 'Задание * : Исследование T1 для звена №6');
hold on; grid on;

T1_list = [0.8, 0.5, 0.2, 0.05];
for T1_new = T1_list
    sys_new = tf(K, [T2^2, T1_new, 1]);
    step(sys_new, t_grid);
end

title('Колебательное звено №6: приближение T1 к 0 (к консервативному)');
xlabel('Время t, с'); ylabel('h(t)');
legend('T1 = 0.8', 'T1 = 0.5', 'T1 = 0.2', 'T1 = 0.05');
hold off;

fprintf('\nПРОВЕРКА РЕЗУЛЬТАТОВ\n');

syms p tau;
Ws_sym = [
    K / p;
    (K * p) / (eps_small * p + 1);
    K;
    K / (T * p + 1);
    K / (T2^2 * p^2 + T1_bound * p + 1);
    K / (T2^2 * p^2 + T1 * p + 1);
    K / (T * p^2 + 1);
    K / (p * (T * p + 1));
    (K * p) / (T * p + 1);
    (K * T * p + K) / (eps_small * p + 1);
    (K * T * p + K) / p
];

for n = 1:n_links
    Y_sym  = Ws_sym(n) * (1 / p);
    h_sym  = ilaplace(Y_sym, p, tau);
    h_fun  = matlabFunction(h_sym, 'Vars', tau);
    h_analytic = h_fun(t_grid);
    if isscalar(h_analytic)
        h_analytic = repmat(h_analytic, size(t_grid));
    end

    [h_numeric, ~] = step(models{n}, t_grid);
    delta_max = max(abs(h_analytic(:) - h_numeric(:)));
    fprintf('Звено №%-2d (%-34s): погрешность = %.2e\n', n, link_names{n}, delta_max);
end