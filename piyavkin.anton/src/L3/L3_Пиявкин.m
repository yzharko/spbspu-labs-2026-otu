clear; clc; close all;

K = 2.8;
T = 0.6;
T1 = 0.6;
T2 = 0.5;
T1a = 1.5;

figdir = fullfile(fileparts(mfilename('fullpath')), 'L3');
if ~exist(figdir, 'dir')
    mkdir(figdir);
end

s = tf('s');

link(1).name = 'Интегрирующее';
link(2).name = 'Дифференцирующее';
link(3).name = 'Усилительное';
link(4).name = 'Апериодическое 1-го порядка';
link(5).name = 'Апериодическое 2-го порядка';
link(6).name = 'Колебательное';
link(7).name = 'Консервативное';
link(8).name = 'Инерционное интегрирующее';
link(9).name = 'Реальное дифференцирующее';
link(10).name = 'Форсирующее 1-го порядка';
link(11).name = 'Изодромное';

link(1).W = K/s;
link(2).W = K*s;
link(3).W = tf(K, 1);
link(4).W = K/(T*s + 1);
link(5).W = K/(T2^2*s^2 + T1a*s + 1);
link(6).W = K/(T2^2*s^2 + T1*s + 1);
link(7).W = K/(T*s^2 + 1);
link(8).W = K/(s*(T*s + 1));
link(9).W = K*s/(T*s + 1);
link(10).W = K*(T*s + 1);
link(11).W = K*(T*s + 1)/s;

w0 = 1/sqrt(T);
w = unique([logspace(-2, 2, 1200), linspace(0.97*w0, 1.03*w0, 60)]);
w(abs(w - w0) < 1e-6) = [];
gap = abs(w - w0) < 0.01*w0;

for k = 1:11
    [re, im] = nyquist(link(k).W, w);
    [m, p] = bode(link(k).W, w);
    link(k).re = squeeze(re).';
    link(k).im = squeeze(im).';
    link(k).L = 20*log10(squeeze(m).');
    link(k).phase = squeeze(p).';
end
link(7).L(gap) = NaN;

for k = 1:11
    f = figure('Visible', 'off', 'Color', 'white', ...
               'Name', link(k).name, 'Position', [100 100 1100 700]);

    subplot(2, 2, [1 3]); hold on; grid on; box on;
    if k == 3
        plot(K, 0, 'o', 'MarkerSize', 5, 'LineWidth', 1.3);
    elseif k == 7
        re = link(k).re;
        re(gap) = NaN;
        plot(re, zeros(size(re)), 'b', 'LineWidth', 1.3);
    else
        plot(link(k).re, link(k).im, 'b', 'LineWidth', 1.3);
        plot(link(k).re, -link(k).im, '--', 'Color', [0.6 0.6 0.6]);
    end
    r = min(max(1.25*max([abs(link(k).re) abs(link(k).im)]), 1.2*K), 4*K);
    if k == 3 || k == 7
        r = 1.6*K;
    end
    axis equal; xlim([-r r]); ylim([-r r]);
    xlabel('Re W(j\omega)'); ylabel('Im W(j\omega)'); title('АФЧХ');

    subplot(2, 2, 2); grid on; box on;
    semilogx(w, link(k).L, 'b', 'LineWidth', 1.3);
    xlabel('\omega, рад/с'); ylabel('L, дБ'); title('ЛАЧХ');

    subplot(2, 2, 4); grid on; box on;
    semilogx(w, link(k).phase, 'r', 'LineWidth', 1.3);
    xlabel('\omega, рад/с'); ylabel('\psi, град'); title('ЛФЧХ');

    print(f, fullfile(figdir, sprintf('fig%02d.png', k)), '-dpng', '-r200');
    close(f);
end

Kset = [0.7 1.4 2.8 5.6];
colors = lines(numel(Kset));
for mode = 1:2
    f = figure('Visible', 'off', 'Color', 'white', 'Position', [80 80 1200 800]);
    for k = 1:11
        subplot(3, 4, k); hold on; grid on; box on;
        for j = 1:numel(Kset)
            [m, p] = bode(link(k).W*(Kset(j)/K), w);
            if mode == 1
                y = 20*log10(squeeze(m).');
            else
                y = squeeze(p).';
            end
            if k == 7
                y(gap) = NaN;
            end
            semilogx(w, y, 'Color', colors(j, :), 'LineWidth', 1);
        end
        title(sprintf('№%d', k)); xlabel('\omega, рад/с');
        if mode == 1
            ylabel('L, дБ');
        else
            ylabel('\psi, град');
        end
    end
    subplot(3, 4, 12); axis off; hold on;
    leg = cell(1, numel(Kset));
    for j = 1:numel(Kset)
        plot(NaN, NaN, 'Color', colors(j, :), 'LineWidth', 1);
        leg{j} = sprintf('K = %.3g', Kset(j));
    end
    legend(leg, 'Location', 'west'); legend boxoff;
    if mode == 1
        fname = 'fig12_K_LACHX.png';
    else
        fname = 'fig13_K_LFCHX.png';
    end
    print(f, fullfile(figdir, fname), '-dpng', '-r200');
    close(f);
end

Tset = [0.12 0.30 0.60 1.20 3.00];
idxT = [4 7 8 9 10 11];
for mode = 1:2
    f = figure('Visible', 'off', 'Color', 'white', 'Position', [80 80 1200 700]);
    for q = 1:numel(idxT)
        k = idxT(q);
        subplot(2, 3, q); hold on; grid on; box on;
        for j = 1:numel(Tset)
            sys = make_link(k, Tset(j), T1, T2, T1a, K, s);
            [m, p] = bode(sys, w);
            if mode == 1
                y = 20*log10(squeeze(m).');
            else
                y = squeeze(p).';
            end
            if k == 7
                y(abs(w - 1/sqrt(Tset(j))) < 0.01/sqrt(Tset(j))) = NaN;
            end
            semilogx(w, y, 'LineWidth', 1, ...
                     'DisplayName', sprintf('T = %.2f с', Tset(j)));
        end
        title(sprintf('Звено №%d', k)); xlabel('\omega, рад/с');
        if mode == 1
            ylabel('L, дБ');
        else
            ylabel('\psi, град');
        end
        legend('show', 'Location', 'best', 'FontSize', 7); legend boxoff;
    end
    if mode == 1
        fname = 'fig14_T_LACHX.png';
    else
        fname = 'fig15_T_LFCHX.png';
    end
    print(f, fullfile(figdir, fname), '-dpng', '-r200');
    close(f);
end

panel(1).num = 5; panel(1).par = 'T1'; panel(1).val = [1.0 1.2 1.5 2.0 2.6];
panel(2).num = 5; panel(2).par = 'T2'; panel(2).val = [0.20 0.30 0.40 0.50];
panel(3).num = 6; panel(3).par = 'T1'; panel(3).val = [0.10 0.25 0.40 0.60 0.85];
panel(4).num = 6; panel(4).par = 'T2'; panel(4).val = [0.35 0.50 0.75 1.00];
for mode = 1:2
    f = figure('Visible', 'off', 'Color', 'white', 'Position', [80 80 1100 750]);
    for q = 1:4
        subplot(2, 2, q); hold on; grid on; box on;
        for j = 1:numel(panel(q).val)
            value = panel(q).val(j);
            if strcmp(panel(q).par, 'T1') && panel(q).num == 5
                sys = make_link(5, T, T1, T2, value, K, s);
            elseif strcmp(panel(q).par, 'T1')
                sys = make_link(6, T, value, T2, T1a, K, s);
            else
                sys = make_link(panel(q).num, T, T1, value, T1a, K, s);
            end
            [m, p] = bode(sys, w);
            if mode == 1
                y = 20*log10(squeeze(m).');
            else
                y = squeeze(p).';
            end
            semilogx(w, y, 'LineWidth', 1, ...
                     'DisplayName', sprintf('%s = %.2f с', panel(q).par, value));
        end
        title(sprintf('№%d: %s', panel(q).num, panel(q).par));
        xlabel('\omega, рад/с');
        if mode == 1
            ylabel('L, дБ');
        else
            ylabel('\psi, град');
        end
        legend('show', 'Location', 'best', 'FontSize', 7); legend boxoff;
    end
    if mode == 1
        fname = 'fig16_T1T2_LACHX.png';
    else
        fname = 'fig17_T1T2_LFCHX.png';
    end
    print(f, fullfile(figdir, fname), '-dpng', '-r200');
    close(f);
end

fid = fopen(fullfile(figdir, 'zero_db_crossings.csv'), 'w');
fprintf(fid, 'link,K,omega_rad_s\n');
for k = 1:11
    for j = 1:numel(Kset)
        [m, ~] = bode(link(k).W*(Kset(j)/K), w);
        L = 20*log10(squeeze(m).');
        if k == 7
            L(gap) = NaN;
        end
        good = isfinite(L);
        wg = w(good);
        Lg = L(good);
        idx = find(Lg(1:end-1).*Lg(2:end) < 0);
        if isempty(idx)
            fprintf(fid, '%d,%.6g,\n', k, Kset(j));
        end
        for q = idx
            a = -Lg(q)/(Lg(q+1) - Lg(q));
            omega = 10^(log10(wg(q)) + a*(log10(wg(q+1)) - log10(wg(q))));
            fprintf(fid, '%d,%.6g,%.8g\n', k, Kset(j), omega);
        end
    end
end
fclose(fid);

dsc = sqrt(T1a^2 - 4*T2^2);
zeta = T1/(2*T2);
omega_r = sqrt(1 - 2*zeta^2)/T2;
Amax = K/(2*zeta*sqrt(1 - zeta^2));

fprintf('Сопрягающие частоты звена №5: %.4f и %.4f рад/с\n', ...
        2/(T1a + dsc), 2/(T1a - dsc));
fprintf('Колебательное звено: zeta = %.3f, omega_r = %.4f рад/с\n', zeta, omega_r);
fprintf('Резонансный максимум: A = %.4f, L = %.4f дБ\n', Amax, 20*log10(Amax));

function sys = make_link(num, T, T1, T2, T1a, K, s)
    switch num
        case 4
            sys = K/(T*s + 1);
        case 5
            sys = K/(T2^2*s^2 + T1a*s + 1);
        case 6
            sys = K/(T2^2*s^2 + T1*s + 1);
        case 7
            sys = K/(T*s^2 + 1);
        case 8
            sys = K/(s*(T*s + 1));
        case 9
            sys = K*s/(T*s + 1);
        case 10
            sys = K*(T*s + 1);
        case 11
            sys = K*(T*s + 1)/s;
    end
end
