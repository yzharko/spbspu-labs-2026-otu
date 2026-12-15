clear; clc; close all;

syms s K_ T_ positive;
syms t real;

dt = 0.01;
time =  0:dt:15;

% параметры варианта
K = 0.8; 
T = 0.5; 
T1 = 0.7; 
T2 = 0.5;

T1_aper = 1.2; % T1 >= 2*T2 для апериодичного 2п (5)

W = cell(11,1);
h = cell(11,1);
w = cell(11,1);
names = cell(11,1);

W{1} = K / s;
names{1} = 'Интегр. идеальное';
W{2} = K * s;
names{2} = 'Дифф. идеальное';
W{3} = K;
names{3} = 'Усил. безынерционное';
W{4} = K / (T * s + 1);
names{4} = 'Апериод. 1 порядка';
W{5} = K / (T2^2 * s^2 + T1_aper * s + 1);
names{5} = 'Апериод. 2 порядка';
W{6} = K / (T2^2 * s^2 + T1 * s + 1);
names{6} = 'Колебательное';
W{7} = K / (T * s^2 + 1);
names{7} = 'Консервативное';
W{8} = K / (s * (T * s + 1));
names{8} = 'Инерц. интегрирующее';
W{9} = K * s / (T * s + 1);
names{9} = 'Реальное дифф.';
W{10} = K * (T * s + 1);
names{10} = 'Фокус. 1 порядка';
W{11} = K * (T * s + 1) / s;
names{11} = 'Изодромное';

% воздействия
U_step = laplace(heaviside(t), t, s);
U_imp = laplace(dirac(t), t, s);

% main

for i = 1:numel(W)
    Y_step = W{i} * U_step;
    h{i} = ilaplace(Y_step, s, t);
    Y_imp = W{i} * U_imp;
    w{i} = ilaplace(Y_imp, s, t);
end

fig1 = figure('Name','h(t)','Color', [1,1,1]);
for i = 1:11
    subplot(3, 4, i);
    hold on;
    grid on;
    y = double(subs(h{i}, t, time));
    plot(time, y, 'g');
    title(names{i});
    xlabel('t');
    ylabel('h(t)');
    hold off;
end
exportgraphics(fig1, 'переходные_функции.png');

fig2 = figure('Name','w(t)','Color', [1,1,1]);
for i = 1:11
    subplot(3, 4, i);
    hold on;
    grid on;
    y = double(subs(w{i}, t, time));
    plot(time, y, 'g');
    title(names{i});
    xlabel('t');
    ylabel('w(t)');
    hold off;
end
exportgraphics(fig2, 'функции_веса.png');

s_tf = tf('s');

W_tf = cell(11,1);

W_tf{1} = K / s_tf;
W_tf{2} = []; % сингулярность h в t = 0
W_tf{3} = tf(K, 1); 
W_tf{4} = K / (T * s_tf + 1);
W_tf{5} = K / (T2^2 * s_tf^2 + T1_aper * s_tf + 1);
W_tf{6} = K / (T2^2 * s_tf^2 + T1 * s_tf + 1);
W_tf{7} = K / (T * s_tf^2 + 1);
W_tf{8} = K / (s_tf * (T * s_tf + 1));
W_tf{9} = K * s_tf / (T * s_tf + 1);
W_tf{10} = []; % сингулярность h в t = 0
W_tf{11} = K * (T * s_tf + 1) / s_tf;

fig3 = figure('Name','control h(t)','Color', [1,1,1]);
for i = 1:numel(W_tf)
    if ~isempty(W_tf{i})
        subplot(3, 4, i);
        hold on;
        grid on;
        h_tf = step(W_tf{i}, time);
        plot(time, h_tf,'g');
        title(names{i});
        xlabel('t');
        ylabel('h_tf(t)');
        hold off;
    end
end
exportgraphics(fig3, 'проверка_ступень.png');

W_tf{3} = []; % опять сингулярность, но уже w в t = 0

fig4 = figure('Name','control w(t)','Color', [1,1,1]);
for i = 1:numel(W_tf)
    if ~isempty(W_tf{i})
        subplot(3, 4, i);
        hold on;
        grid on;
        w_tf = impulse(W_tf{i}, time);
        plot(time, w_tf,'g');
        title(names{i});
        xlabel('t');
        ylabel('w_tf(t)');
        hold off;
    end
end
exportgraphics(fig4, 'проверка_импульс.png');

% *

K_ = 0.2:0.4:1.8;
T_ = 0.2:0.4:1.0;

fig5 = figure('Name','K dependency','Color', [1,1,1]);

subplot(1, 2, 1);
hold on;
grid on;
for k = K_
    W_k = k / (T * s_tf + 1);
    h_k = step(W_k, time);
    plot(time, h_k);
end
legend('K=0.2','K=0.6','K=1.0',...
    'K=1.4','K=1.8','Location', 'northeast');
title(string(names{4}) + ' h(k)');
xlabel('t');
ylabel('h_k(t)');
hold off;

subplot(1, 2, 2);
hold on;
grid on;
for k = K_
    W_k = k / (T2^2 * s_tf^2 + T1 * s_tf + 1);
    w_k = impulse(W_k, time);
    plot(time, w_k);
end
legend('K=0.2','K=0.6','K=1.0',...
    'K=1.4','K=1.8','Location', 'northeast');
title(string(names{6}) + ' w(k)');
xlabel('t');
ylabel('w_k(t)');
hold off;
exportgraphics(fig5, 'зависимость_к.png');

fig6 = figure('Name','T dependency','Color', [1,1,1]);

subplot(1, 2, 1);
hold on;
grid on;
for tau = T_
    W_T = K / (tau * s_tf + 1);
    h_T = step(W_T, time);
    plot(time, h_T);
end
legend('T=0.2','T=0.6','T=1.0',...
        'Location', 'northeast');
title(string(names{4}) + ' h(k)');
xlabel('t');
ylabel('h_T(t)');
hold off;

subplot(1, 2, 2);
hold on;
grid on;
for tau = T_
    W_T = K / (tau * s_tf + 1);
    w_T = impulse(W_T, time);
    plot(time, w_T);
end
legend('T=0.2','T=0.6','T=1.0',...
        'Location', 'northeast');
title(string(names{4}) + ' w(k)');
xlabel('t');
ylabel('w_T(t)');
hold off;

exportgraphics(fig6, 'зависимость_t.png');

fig7 = figure('Name','T dependency aperiodic','Color', [1,1,1]);

T_ = cell2mat({5.0 * T, 2.0 * T, T, T / 2.0, T / 5.0});
subplot(1, 2, 1);
hold on;
grid on;
for tau = T_
    W_T = K / (tau * s_tf + 1);
    h_T = step(W_T, time);
    plot(time, h_T);
end
legend('T=5T','T=2T','T=T',...
    'T=T/2','T=T/5', 'Location', 'northeast');
title(string(names{4}) + ' h(k)');
xlabel('t');
ylabel('h_T(t)');
hold off;

subplot(1, 2, 2);
hold on;
grid on;
for tau = T_
    W_T = K / (tau * s_tf + 1);
    w_T = impulse(W_T, time);
    plot(time, w_T);
end
legend('T=5T','T=2T','T=T',...
    'T=T/2','T=T/5', 'Location', 'northeast');
title(string(names{4}) + ' w(k)');
xlabel('t');
ylabel('w_T(t)');
hold off;

exportgraphics(fig7, 'зависимость_t_апер.png');

fig8 = figure('Name','T1 dependency periodic','Color', [1,1,1]);

T_ = 0.1:0.2:T1;
subplot(1, 2, 1);
hold on;
grid on;
W_T = K / (T2^2 * s_tf^2 + 0.01 * s_tf + 1);
h_T = step(W_T, time);
plot(time, h_T);
for tau = T_
    W_T = K / (T2^2 * s_tf^2 + tau * s_tf + 1);
    h_T = step(W_T, time);
    plot(time, h_T);
end
legend('T=0.01','T=0.1','T=0.3','T=0.5',...
    'T=0.7','Location', 'northeast');
title(string(names{6}) + ' h(k)');
xlabel('t');
ylabel('h_T(t)');
hold off;

subplot(1, 2, 2);
hold on;
grid on;
W_T = K / (T2^2 * s_tf^2 + 0.01 * s_tf + 1);
w_T = impulse(W_T, time);
plot(time, w_T);
for tau = T_
    W_T = K / (T2^2 * s_tf^2 + tau * s_tf + 1);
    w_T = impulse(W_T, time);
    plot(time, w_T);
end
legend('T=0.01','T=0.1','T=0.3','T=0.5',...
    'T=0.7','Location', 'northeast');
title(string(names{6}) + ' w(k)');
xlabel('t');
ylabel('w_T(t)');
hold off;

exportgraphics(fig8, 'зависимость_t1_пер.png');

