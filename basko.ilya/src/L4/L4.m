clc;
clear;
close all;

D_open = [0.1 0.1 1 1];
D_closed = D_open;
D_closed(end) = D_closed(end) + 1;

W_open = tf(1, D_open);
W_closed = feedback(W_open, 1);

H_open = [0.1 1 0; 0.1 1 0; 0 0.1 1];
H_closed = [0.1 2 0; 0.1 1 0; 0 0.1 2];
minors_open = zeros(1, 3);
minors_closed = zeros(1, 3);

for i = 1:3
    minors_open(i) = det(H_open(1:i, 1:i));
    minors_closed(i) = det(H_closed(1:i, 1:i));
end

disp('Матрица Гурвица разомкнутой системы:');
disp(H_open);
disp('Миноры разомкнутой системы:');
disp(minors_open);
disp('Матрица Гурвица замкнутой системы:');
disp(H_closed);
disp('Миноры замкнутой системы:');
disp(minors_closed);

p_open = pole(W_open);
p_closed = pole(W_closed);
disp('Полюса разомкнутой системы:');
disp(p_open);
disp('Полюса замкнутой системы:');
disp(p_closed);

w0 = sqrt(10);
R = 50;
w = logspace(-3, log10(R), 5000);
[re, im] = nyquist(W_open, w);
re = reshape(re, 1, []);
im = reshape(im, 1, []);
gap = find(w >= w0, 1);
re(gap) = NaN;
im(gap) = NaN;

delta = 0.1;
theta = linspace(-pi/2, pi/2, 600);
s_path = [1i*linspace(-R, -w0-delta, 1000), ...
    -1i*w0 + delta*exp(1i*theta), ...
    1i*linspace(-w0+delta, w0-delta, 1600), ...
    1i*w0 + delta*exp(1i*theta), ...
    1i*linspace(w0+delta, R, 1000), ...
    R*exp(1i*linspace(pi/2, -pi/2, 800))];
L_path = 1 ./ polyval(D_open, s_path);

F = 1 + L_path;
N = round(-sum(angle(F(2:end)./F(1:end-1))) / (2*pi));
P = sum(real(p_open) > 1e-8);
fprintf('\nНайквист: P = %d, N = %d, Z = P + N = %d\n', P, N, P+N);
fprintf('Полюсов замкнутой системы справа: %d\n', sum(real(p_closed) > 1e-8));

subplot_count = 2;
figure('Name', 'Критерий Найквиста', 'Color', 'w', ...
    'Position', [50 100 1350 620]);
subplot(1, 2, 1);
plot(re, im, 'b', re, -im, 'r--', 'LineWidth', 1.3);
hold on;
plot(-1, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 2);
legend('\omega > 0', '\omega < 0', '(-1, 0)', ...
    'Location', 'best', 'AutoUpdate', 'off');
title('Частотные ветви');

subplot(1, 2, 2);
plot(real(L_path), imag(L_path), 'b', 'LineWidth', 1.3);
hold on;
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
title(sprintf('С обходом полюсов: N = %d', N));

for i = 1:subplot_count
    subplot(1, 2, i);
    grid on; box on;
    xline(0, 'k:'); yline(0, 'k:');
    xlim([-6 3]); ylim([-6 6]);
    xlabel('Re W(s)'); ylabel('Im W(s)');
end
sgtitle('Годограф Найквиста разомкнутой системы', 'Color', 'k');

w = linspace(0, 20, 5000);
Djw = polyval(D_closed, 1i*w);

figure('Name', 'Критерий Михайлова', 'Color', 'w', ...
    'Position', [50 100 1350 620]);
for i = 1:subplot_count
    subplot(1, 2, i);
    if i == 1
        part = true(size(w));
        title_text = 'Полная кривая';
    else
        part = w <= 5;
        title_text = 'Начальный участок';
    end
    plot(real(Djw(part)), imag(Djw(part)), 'b', 'LineWidth', 1.5);
    hold on;
    plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g');
    xline(0, 'k:'); yline(0, 'k:');
    grid on; box on;
    xlabel('Re D(j\omega)'); ylabel('Im D(j\omega)');
    title(title_text);
end
sgtitle('Кривая Михайлова замкнутой системы', 'Color', 'k');

t = 0:0.01:20;
systems = {W_open, W_closed};
names = {'Разомкнутая система', 'Замкнутая система'};

figure('Name', 'Переходные процессы', 'Color', 'w', ...
    'Position', [100 50 1050 800]);
for i = 1:numel(systems)
    subplot(2, 1, i);
    [y, t_out] = step(systems{i}, t);
    plot(t_out, y, 'b', 'LineWidth', 1.4);
    grid on; box on;
    xlabel('t, с'); ylabel('h(t)');
    title(names{i});
end
sgtitle('Отклики на единичный скачок', 'Color', 'k');

for ax = reshape(findall(groot, 'Type', 'axes'), 1, [])
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', ...
        'GridColor', [0.5 0.5 0.5], 'FontSize', 11);
    ax.Title.Color = 'k';
    ax.XLabel.Color = 'k';
    ax.YLabel.Color = 'k';
    ax.Toolbar.Visible = 'off';
end
set(findall(groot, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k');
