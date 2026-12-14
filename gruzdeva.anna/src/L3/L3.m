clear; clc; close all;

K = 0.50; T = 0.10; T1 = 0.30; T2 = 0.60; T1A = 1.00;
s = tf('s');

w = logspace(-2, 2, 1000);

names = {'1. Интегрирующее', '2. Дифференцирующее', '3. Усилительное', ...
    '4. Апериодическое 1-го', '5. Апериодическое 2-го', '6. Колебательное', ...
    '7. Консервативное', '8. Инерционное интегр.', '9. Реальное дифф.', ...
    '10. Форсирующее', '11. Изодромное'};

for i = 1:11
    W = make_tf(i, K, T, T1, T2, T1A);

    fig = figure('Name', names{i}, 'Position', [100 100 1000 350]);

    subplot(1,3,1);
    if i == 1 || i == 2 || i == 7
        H = squeeze(freqresp(W, w));
        plot(real(H), imag(H), 'b-', 'LineWidth', 1.5); grid on;
    elseif i == 3
        plot(K, 0, 'bo', 'MarkerSize', 6, 'MarkerFaceColor', 'b'); grid on;
    else
        nyquist(W, w); grid on;
    end
    title('АФЧХ');

    subplot(1,3,2); [mag,~,wout] = bode(W, w); semilogx(wout, 20*log10(squeeze(mag))); title('ЛАЧХ'); grid on; xlabel('\omega'); ylabel('L, дБ');
    subplot(1,3,3); [~,ph,wout] = bode(W, w); semilogx(wout, squeeze(ph)); title('ЛФЧХ'); grid on; xlabel('\omega'); ylabel('\psi, град');
    sgtitle(names{i});
end

figure('Name', 'ЛАЧХ от K', 'Position', [50 50 1400 900]);
K_vals = [0.5, 1.0, 1.5, 2.0, 5.0];
for i = 1:11
    subplot(3, 4, i); hold on; grid on;
    for k = K_vals
        W = make_tf(i, k, T, T1, T2, T1A);
        [mag,~,wout] = bode(W, w);
        semilogx(wout, 20*log10(squeeze(mag)), 'LineWidth', 1.2);
    end
    title(names{i}, 'FontSize', 8);
end
subplot(3,4,12); axis off; hold on;
for k = 1:length(K_vals), plot(NaN, NaN, 'LineWidth', 1.2); end
legend(arrayfun(@(x) sprintf('K=%.1f', x), K_vals, 'UniformOutput', false), 'Location', 'best');
sgtitle('ЛАЧХ при изменении K', 'FontSize', 14, 'FontWeight', 'bold');

figure('Name', 'ЛФЧХ от K', 'Position', [60 60 1400 900]);
for i = 1:11
    subplot(3, 4, i); hold on; grid on;
    for k = K_vals
        W = make_tf(i, k, T, T1, T2, T1A);
        [~,ph,wout] = bode(W, w);
        semilogx(wout, squeeze(ph), 'LineWidth', 1.2);
    end
    title(names{i}, 'FontSize', 8);
end
subplot(3,4,12); axis off; hold on;
for k = 1:length(K_vals), plot(NaN, NaN, 'LineWidth', 1.2); end
legend(arrayfun(@(x) sprintf('K=%.1f', x), K_vals, 'UniformOutput', false), 'Location', 'best');
sgtitle('ЛФЧХ при изменении K', 'FontSize', 14, 'FontWeight', 'bold');

figure('Name', 'ЛАЧХ от T', 'Position', [70 70 1400 900]);
T_vals = [0.1, 0.5, 1.0, 2.0, 5.0];
for i = 1:11
    subplot(3, 4, i); hold on; grid on;
    for t_val = T_vals
        if i == 5 || i == 6
            W = make_tf(i, K, T, T1, t_val, T1A);
        else
            W = make_tf(i, K, t_val, T1, T2, T1A);
        end
        [mag,~,wout] = bode(W, w);
        semilogx(wout, 20*log10(squeeze(mag)), 'LineWidth', 1.2);
    end
    title(names{i}, 'FontSize', 8);
end
subplot(3,4,12); axis off; hold on;
for t = 1:length(T_vals), plot(NaN, NaN, 'LineWidth', 1.2); end
legend(arrayfun(@(x) sprintf('T=%.1f', x), T_vals, 'UniformOutput', false), 'Location', 'best');
sgtitle('ЛАЧХ при изменении T', 'FontSize', 14, 'FontWeight', 'bold');

figure('Name', 'ЛФЧХ от T', 'Position', [80 80 1400 900]);
for i = 1:11
    subplot(3, 4, i); hold on; grid on;
    for t_val = T_vals
        if i == 5 || i == 6
            W = make_tf(i, K, T, T1, t_val, T1A);
        else
            W = make_tf(i, K, t_val, T1, T2, T1A);
        end
        [~,ph,wout] = bode(W, w);
        semilogx(wout, squeeze(ph), 'LineWidth', 1.2);
    end
    title(names{i}, 'FontSize', 8);
end
subplot(3,4,12); axis off; hold on;
for t = 1:length(T_vals), plot(NaN, NaN, 'LineWidth', 1.2); end
legend(arrayfun(@(x) sprintf('T=%.1f', x), T_vals, 'UniformOutput', false), 'Location', 'best');
sgtitle('ЛФЧХ при изменении T', 'FontSize', 14, 'FontWeight', 'bold');

disp('Мы строили строили и наконец построили');

function W = make_tf(i, K, T, T1, T2, T1A)
    s = tf('s');
    switch i
        case 1,  W = K / s;
        case 2,  W = K * s;
        case 3,  W = tf(K, 1);
        case 4,  W = K / (T*s + 1);
        case 5,  W = K / (T2^2 * s^2 + T1A * s + 1);
        case 6,  W = K / (T2^2 * s^2 + T1 * s + 1);
        case 7,  W = K / (T*s^2 + 1);
        case 8,  W = K / (s * (T*s + 1));
        case 9,  W = K * s / (T*s + 1);
        case 10, W = K * (T*s + 1);
        case 11, W = K * (T*s + 1) / s;
    end
end
