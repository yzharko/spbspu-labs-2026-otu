clear; clc; close all;

s = tf('s');

% параметры варианта
K = 0.8; 
T = 0.5; 
T1 = 0.7; 
T2 = 0.5;

T1_aper = 1.2; % T1 >= 2*T2 для апериодичного 2п (5)

W = cell(11,1);
names = cell(11,1);

omega = logspace(-1.7,2.3,2000);

W{1} = K / s;
names{1} = 'Интегр. идеальное';
W{2} = K * s;
names{2} = 'Дифф. идеальное';
W{3} = tf(K, 1);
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

% main

fig1 = figure('Name','АФЧХ','Color', [1,1,1]);
for i = 1:numel(W)
    subplot(3, 4, i);
    hold on;
    grid on;
    [re,im] = nyquist(W{i}, omega);
    re = squeeze(re);
    im = squeeze(im);
    if isscalar(re)
        re = repmat(re, size(omega));
        im = repmat(im, size(omega));
    end
    plot(re, im,'g');
    if i == 3
        plot(re(1),im(1),'go','MarkerFaceColor', 'b');
    else
        plot(re(end), im(end),'ks','MarkerFaceColor', 'r');
    end
    if max(re) - min(re) < 1e-5
        xlim(round(mean(re)) + [-1 1]);
    end
    if i == 3
        xlim([(K - 1) (K + 1)]);
        ylim([-1 1]);
    elseif i == 7
        xlim([-2 8]);
        ylim([-1 1]);
    elseif i == 8
        xlim([-0.5 0]);
        ylim([-60 0]);
    end
    title(names{i});
    xlabel('Re');
    ylabel('Im');
    hold off;
end
exportgraphics(fig1, 'АФЧХ.png');

fig2 = figure('Name','ЛАЧХ','Color', [1,1,1]);
fig3 = figure('Name','ЛФЧХ','Color', [1,1,1]);
for i = 1:numel(W)
    figure(fig2);
    subplot(3, 4, i);
    hold on;
    grid on;
    [amp,psi,w_o] = bode(W{i}, omega);
    amp = squeeze(amp);
    psi = squeeze(psi);
    semilogx(w_o, 20 * log10(amp), 'g');
    if i == 3
        xlim([-2 8]);
        ylim([-20 20]);
    end
    set(gca,'XScale','log');
    xlabel('w');
    ylabel('L, dB');
    title(string(names{i})+' L(w)');
    hold off;
    figure(fig3);
    subplot(3, 4, i);
    hold on;
    grid on;
    semilogx(w_o, psi, 'r');
    set(gca,'XScale','log');
    xlabel('w');
    ylabel('psi, dec');
    title(string(names{i})+' psi(w)');
    hold off;
end
exportgraphics(fig2, 'ЛАЧХ.png');
exportgraphics(fig3, 'ЛФЧХ.png');

K_ = 0.2:0.4:1.8;
T_ = 0.2:0.2:1.0;

W_t = cell(11,5);

for t = 1:numel(T_)
    W_t{1,t} = K / s;
    W_t{2,t} = K * s;
    W_t{3,t} = tf(K, 1);
    W_t{4,t} = K / (T_(t) * s + 1);
    W_t{5,t} = K / (T_(t)^2 * s^2 + T1_aper * (t * 2 / 5) * s + 1);
    W_t{6,t} = K / (T_(t)^2 * s^2 + T1 * (t * 2 / 5) * s + 1);
    W_t{7,t} = K / (T_(t) * s^2 + 1);
    W_t{8,t} = K / (s * (T_(t) * s + 1));
    W_t{9,t} = K * s / (T_(t) * s + 1);
    W_t{10,t} = K * (T_(t) * s + 1);
    W_t{11,t} = K * (T_(t) * s + 1) / s;
end

fig4 = figure('Name','ЛАЧХ(K)','Color', [1,1,1]);
fig5 = figure('Name','ЛФЧХ(K)','Color', [1,1,1]);
for i = 1:numel(W)
    for k = K_
        figure(fig4);
        subplot(3, 4, i);
        hold on;
        grid on;
        [amp,psi,w_o] = bode(W{i}*(k/K), omega);
        amp = squeeze(amp);
        psi = squeeze(psi);
        semilogx(w_o, 20 * log10(amp));
        legend('K=0.2','K=0.6','K=1.0',...
            'K=1.4','K=1.8','Location', 'best');
        hold off;
        figure(fig5);
        subplot(3, 4, i);
        hold on;
        grid on;
        semilogx(w_o, psi);
        legend('K=0.2','K=0.6','K=1.0',...
            'K=1.4','K=1.8','Location', 'best');
        hold off;
    end
    figure(fig4);
    subplot(3, 4, i);
    hold on;
    grid on;
    if i == 3
        xlim([-2 8]);
        ylim([-20 20]);
    end
    set(gca,'XScale','log');
    xlabel('w');
    ylabel('L, dB');
    title(string(names{i})+' L(w)');
    figure(fig5);
    hold on;
    grid on;
    set(gca,'XScale','log');
    xlabel('w');
    ylabel('psi, dec');
    title(string(names{i})+' psi(w)');
    hold off;
end
exportgraphics(fig4, 'ЛАЧХ_K.png');
exportgraphics(fig5, 'ЛФЧХ_K.png');

fig6 = figure('Name','ЛАЧХ(T)','Color', [1,1,1]);
fig7 = figure('Name','ЛФЧХ(T)','Color', [1,1,1]);
for i = 1:numel(W)
    for t = 1:numel(T_)
        figure(fig6);
        subplot(3, 4, i);
        hold on;
        grid on;
        [amp,psi,w_o] = bode(W_t{i,t}, omega);
        amp = squeeze(amp);
        psi = squeeze(psi);
        semilogx(w_o, 20 * log10(amp));
        legend('T=0.2','T=0.4','T=0.6',...
            'T=0.8','T=1.0','Location', 'best');
        hold off;
        figure(fig7);
        subplot(3, 4, i);
        hold on;
        grid on;
        semilogx(w_o, psi);
        legend('T=0.2','T=0.4','T=0.6',...
            'T=0.8','T=1.0','Location', 'best');
        hold off;
    end
    figure(fig6);
    subplot(3, 4, i);
    hold on;
    grid on;
    if i == 3
        xlim([-2 8]);
        ylim([-20 20]);
    end
    set(gca,'XScale','log');
    xlabel('w');
    ylabel('L, dB');
    title(string(names{i})+' L(w)');
    figure(fig7);
    hold on;
    grid on;
    set(gca,'XScale','log');
    xlabel('w');
    ylabel('psi, dec');
    title(string(names{i})+' psi(w)');
    hold off;
end
exportgraphics(fig6, 'ЛАЧХ_T.png');
exportgraphics(fig7, 'ЛФЧХ_T.png');
