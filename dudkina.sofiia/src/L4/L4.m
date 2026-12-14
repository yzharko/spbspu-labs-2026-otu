s = tf('s');
Wopen = 10/(s^5 + 3*s^4 + 2*s^3 + 2*s^2 + s + 1);
Wclosed = feedback(Wopen, 1);  % Единичная отрицательная обратная связь.

[~, denOpen] = tfdata(Wopen, 'v');
[~, denClosed] = tfdata(Wclosed, 'v');
disp('Коэффициенты характеристического полинома замкнутой системы:');
disp(denClosed);

% Критерий Гурвица
polesOpen = checkHurwitz(denOpen, 'Разомкнутая система');
checkHurwitz(denClosed, 'Замкнутая система');

% Критерий Найквиста
w = unique([logspace(-4, 2, 3501), 1]);

[re, ~] = nyquist(Wopen, w);
P = nnz(real(polesOpen) > 0);

% Для варианта 6 Re D(jw) = 3*(w^2 - 1/3)^2 + 2/3 > 0.
% Поэтому годограф лежит справа от мнимой оси и не охватывает (-1, 0).
N = 0;
Z = P + N;

fprintf('\nКритерий Найквиста\n');
fprintf('P = %d, N = %d, Z = %d\n', P, N, Z);
fprintf('Проверка по точкам годографа. Минимум Re W(jw) = %.3g\n', min(re(:)));
if Z > 0
    disp('Замкнутая система неустойчива по критерию Найквиста.');
else
    disp('Замкнутая система устойчива по критерию Найквиста.');
end

window = figure('Color', 'w', 'Name', 'ЛР №4. Годограф Найквиста', ...
    'NumberTitle', 'off', 'Units', 'normalized', 'Position', [.08 .20 .84 .60]);
layout = tiledlayout(window, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

opts = nyquistoptions;
opts.Grid = 'on';

fullPlot = nyquistplot(layout, Wopen, w, opts);
fullPlot.Layout.Tile = 1;
fullPlot.Title.String = 'Годограф разомкнутой системы';

opts.XLim = {[-1.5 2.5]};
opts.YLim = {[-0.4 0.4]};
opts.XLimMode = 'manual';
opts.YLimMode = 'manual';
detailPlot = nyquistplot(layout, Wopen, w, opts);
detailPlot.Layout.Tile = 2;
detailPlot.Title.String = 'Окрестность точки (-1, 0)';

% Прямая проверка устойчивости
tOpen = 0:0.01:20;
tClosed = 0:0.01:14;
[yOpen, tOpen] = step(Wopen, tOpen);
[yClosed, tClosed] = step(Wclosed, tClosed);

figure('Color', 'w', 'Name', 'Прямая проверка устойчивости');
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
plot(tOpen, yOpen, 'LineWidth', 1.5);
grid on;
title('Разомкнутая система');
xlabel('Время, с');
ylabel('Выход y(t)');
xlim([0 20]);

nexttile;
plot(tClosed, yClosed, 'LineWidth', 1.5);
grid on;
title('Замкнутая система');
xlabel('Время, с');
ylabel('Выход y(t)');
xlim([0 14]);

function poles = checkHurwitz(a, name)
    H = [a(2) a(4) a(6) 0    0;
         a(1) a(3) a(5) 0    0;
         0    a(2) a(4) a(6) 0;
         0    a(1) a(3) a(5) 0;
         0    0    a(2) a(4) a(6)];

    minors = zeros(1, 5);
    for k = 1:5
        minors(k) = det(H(1:k, 1:k));
    end
    poles = roots(a);

    fprintf('\n%s\n', name);
    disp('Матрица Гурвица:');
    disp(H);
    fprintf('Ведущие главные миноры: %g, %g, %g, %g, %g\n', minors);
    disp('Корни характеристического полинома:');
    disp(poles);

    if all(minors > 0)
        disp('Система устойчива по критерию Гурвица.');
    else
        disp('Система неустойчива по критерию Гурвица.');
    end
end
