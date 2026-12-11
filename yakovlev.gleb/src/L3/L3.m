% Во время выполнения этой лабы у меня зуб заболел, это знак
K = 2.6;
T = 0.3;
T1 = 0.6;
T2 = 0.5;
T11 = 1.25; % T11 >= 2*T2 = 1.0

w = logspace(-2, 2, 1000);

% 1. Интегрирующее (идеальное)
W1 = tf(K, [1 0]);
figure(1); bode(W1, w); grid on; title('Интегрирующее (идеальное)');

% 2. Дифференцирующее (идеальное)
W2 = tf([K 0], 1);
figure(2); bode(W2, w); grid on; title('Дифференцирующее (идеальное)');

% 3. Усилительное (безынерционное) — влияние K
figure(3); hold on;
K_vals = [0.5*K, K, 2*K];
for k_val = K_vals
    bode(tf(k_val, 1), w);
end
grid on; title('Усилительное (безынерционное), K');
legend(arrayfun(@(x) sprintf('K = %.2g', x), K_vals, 'UniformOutput', false));

% 4. Апериодическое 1-го порядка
W4 = tf(K, [T 1]);

% 5. Апериодическое 2-го порядка (АФЧХ и влияние T2)
W5 = tf(K, [T2^2 T11 1]);
figure(4); nyquist(W5); grid on; title('Апериодическое 2-го порядка');

figure(5); hold on;
T2_ap_vals = [0.25, 0.5, 0.625];
for t2_v = T2_ap_vals
    bode(tf(K, [t2_v^2 T11 1]), w);
end
grid on; title(sprintf('Апериодическое 2-го порядка, T11 = %.2f', T11));
legend(arrayfun(@(x) sprintf('T2 = %.3g', x), T2_ap_vals, 'UniformOutput', false));

% 6. Колебательное звено — влияние T1 и T2
figure(6); hold on;
T1_vals = [1.1, 0.75, 0.6, 0.3, 0.1];
for t1_v = T1_vals
    bode(tf(K, [T2^2 t1_v 1]), w);
end
grid on; title(sprintf('Колебательное, T2 = %.1f', T2));
legend(arrayfun(@(x) sprintf('T1 = %.2g', x), T1_vals, 'UniformOutput', false));

figure(7); hold on;
T2_osc_vals = [0.2, 0.35, 0.5, 0.8, 1.0];
for t2_v = T2_osc_vals
    bode(tf(K, [t2_v^2 T1 1]), w);
end
grid on; title(sprintf('Колебательное, T1 = %.1f', T1));
legend(arrayfun(@(x) sprintf('T2 = %.2g', x), T2_osc_vals, 'UniformOutput', false));

% 7. Консервативное звено
W7 = tf(K, [T 0 1]);
figure(8); bode(W7, w); grid on; title('Консервативное');

figure(9); hold on;
T_cons_vals = [0.06, 0.15, 0.3, 0.6, 1.5];
for t_v = T_cons_vals
    bode(tf(K, [t_v 0 1]), w);
end
grid on; title('Консервативное');
legend(arrayfun(@(x) sprintf('T = %.2g', x), T_cons_vals, 'UniformOutput', false));

% 8. Инерционное интегрирующее — влияние K
figure(10); hold on;
for k_val = K_vals
    bode(tf(k_val, [T 1 0]), w);
end
grid on; title('Инерционное интегрирующее, K');
legend(arrayfun(@(x) sprintf('K = %.2g', x), K_vals, 'UniformOutput', false));

% 9. Реальное дифференцирующее
W9 = tf([K*T 0], [T 1]);

% 10. Форсирующее 1-го порядка — номинал, влияние K и T
W10 = tf([K*T K], 1);
figure(11); bode(W10, w); grid on; title('Форсирующее 1-го порядка');

figure(12); hold on;
for k_val = K_vals
    bode(tf([k_val*T k_val], 1), w);
end
grid on; title('Форсирующее 1-го порядка, K');
legend(arrayfun(@(x) sprintf('K = %.2g', x), K_vals, 'UniformOutput', false));

figure(13); hold on;
T_vals = [0.06, 0.15, 0.3, 0.6, 1.5];
for t_v = T_vals
    bode(tf([K*t_v K], 1), w);
end
grid on; title('Форсирующее 1-го порядка');
legend(arrayfun(@(x) sprintf('T = %.2g', x), T_vals, 'UniformOutput', false));

% 11. Изодромное звено — влияние K и T
figure(14); hold on;
for k_val = K_vals
    bode(tf([k_val*T k_val], [1 0]), w);
end
grid on; title('Изодромное, K');
legend(arrayfun(@(x) sprintf('K = %.2g', x), K_vals, 'UniformOutput', false));

figure(15); hold on;
for t_v = T_vals
    bode(tf([K*t_v K], [1 0]), w);
end
grid on; title('Изодромное');
legend(arrayfun(@(x) sprintf('T = %.2g', x), T_vals, 'UniformOutput', false));
