clc;
clear;
close all;

s = tf('s');

W  = 2/(s^4 + 5*s^3 + 5*s^2 + 3*s + 1);
Wz = feedback(W, 1);

[~, D_open]   = tfdata(W, 'v');
[~, D_closed] = tfdata(Wz, 'v');
D_open   = round(D_open, 10);
D_closed = round(D_closed, 10);

fprintf('Характеристическое уравнение разомкнутой системы:\n');
disp(poly2str(D_open, 's'));
fprintf('Характеристическое уравнение замкнутой системы:\n');
disp(poly2str(D_closed, 's'));

%% Критерий Гурвица
fprintf('\nКритерий Гурвица, РАЗОМКНУТАЯ система:\n');
hurwitzCheck(D_open);
fprintf('\nКритерий Гурвица, ЗАМКНУТАЯ система:\n');
hurwitzCheck(D_closed);

%% Годограф Найквиста разомкнутой системы
figure('Color', 'w');
nyquist(W);
axis([-2 2.5 -1.5 1.5]);
title('Годограф Найквиста разомкнутой системы');

[Gm, Pm, Wcg, Wcp] = margin(W);
fprintf('\nЗапас по амплитуде Gm = %.3f (на частоте %.3f рад/с)\n', Gm, Wcg);
fprintf('Годограф пересекает ось Re в точке %.3f\n', -1/Gm);

%% Кривая Михайлова замкнутой системы
w = 0:0.002:2.5;
Djw = polyval(D_closed, 1i*w);

figure('Color', 'w', 'Position', [100 100 1200 500]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
for k = 1:2
    nexttile; hold on; grid on;
    plot(real(Djw), imag(Djw), 'b', 'LineWidth', 1.5);
    plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g');
    xline(0, 'k:'); yline(0, 'k:');
    xlabel('Re D(j\omega)'); ylabel('Im D(j\omega)');
    if k == 1
        title('Кривая Михайлова замкнутой системы');
    else
        axis([-3 4 -2 2]);
        title('Кривая Михайлова (начальный участок)');
    end
end

%% Прямая проверка: корни и переходные процессы
fprintf('\nПолюса РАЗОМКНУТОЙ системы:\n');
disp(pole(W));
fprintf('Полюса ЗАМКНУТОЙ системы:\n');
disp(pole(Wz));

t = 0:0.05:150;
figure('Color', 'w', 'Position', [100 100 1200 500]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
step(W, t); grid on;
title('Переходный процесс разомкнутой системы');
nexttile;
step(Wz, t); grid on;
title('Переходный процесс замкнутой системы');

function hurwitzCheck(D)
n = numel(D) - 1;
H = zeros(n);
for i = 1:n
    for j = 1:n
        idx = 2*j - i;
        if idx >= 0 && idx <= n
            H(i, j) = D(idx + 1);
        end
    end
end
disp(H);
for k = 1:n
    fprintf('  Delta_%d = %8.3f\n', k, det(H(1:k, 1:k)));
end
end

