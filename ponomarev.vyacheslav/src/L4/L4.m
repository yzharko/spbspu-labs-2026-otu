
clc;
clear;
close all;

% Лабораторная работа №4, вариант 8
s = tf('s');
Wopen = 10/(2*s^3 + 2*s^2 + s + 1);
Wclosed = feedback(Wopen, 1);

baseDir = fileparts(mfilename('fullpath'));
plotDir = fullfile(baseDir, 'plots');
if ~exist(plotDir, 'dir')
    mkdir(plotDir);
end

numOpen = 10;
denOpen = [2 2 1 1];
denClosed = [2 2 1 11];
pOpen = roots(denOpen);
pClosed = roots(denClosed);
tol = 1e-7;

% Критерий Гурвица
Hopen = [denOpen(2) denOpen(4) 0; denOpen(1) denOpen(3) 0; 0 denOpen(2) denOpen(4)];
Hclosed = [denClosed(2) denClosed(4) 0; denClosed(1) denClosed(3) 0; 0 denClosed(2) denClosed(4)];
dOpen = [Hopen(1,1), det(Hopen(1:2,1:2)), det(Hopen)];
dClosed = [Hclosed(1,1), det(Hclosed(1:2,1:2)), det(Hclosed)];

fprintf('ЛР №4, вариант 8\n');
fprintf('Wраз(s) = 10/(2s^3 + 2s^2 + s + 1)\n');
fprintf('Wзам(s) = 10/(2s^3 + 2s^2 + s + 11)\n\n');
fprintf('Гурвиц, разомкнутая: Delta1 = %.6g, Delta2 = %.6g, Delta3 = %.6g\n', dOpen);
fprintf('Гурвиц, замкнутая:   Delta1 = %.6g, Delta2 = %.6g, Delta3 = %.6g\n\n', dClosed);

fprintf('Корни разомкнутой системы:\n');
disp(pOpen);
fprintf('Корни замкнутой системы:\n');
disp(pClosed);

nRHPopen = sum(real(pOpen) > tol);
nAxisOpen = sum(abs(real(pOpen)) <= tol);
nRHPclosed = sum(real(pClosed) > tol);
fprintf('Правых корней: разомкнутая %d, замкнутая %d\n', nRHPopen, nRHPclosed);
fprintf('Корней на мнимой оси у разомкнутой системы: %d\n', nAxisOpen);
fprintf('Вывод: разомкнутая на границе устойчивости; замкнутая неустойчива.\n\n');

% Критерий Найквиста
w = logspace(-2, 2, 6000);
[re, im] = nyquist(Wopen, w);
re = squeeze(re);
im = squeeze(im);

shift = 0.02;
radius = 100;
wLine = linspace(-radius, radius, 40001);
theta = linspace(pi/2, -pi/2, 5001);
sContour = [shift + 1i*wLine, shift + radius*exp(1i*theta)];
Gcontour = numOpen./polyval(denOpen, sContour);
phaseContour = unwrap(angle(1 + Gcontour));
nClockwise = round(-(phaseContour(end) - phaseContour(1))/(2*pi));
nP = sum(real(pOpen) > shift);
nZ = nP + nClockwise;

fprintf('Обобщённый Найквист: P = %d, N по часовой стрелке = %d, Z = %d\n', nP, nClockwise, nZ);

fig = figure('Color', 'w', 'Position', [100 100 1300 540]);

subplot(1,2,1);
hold on;
plot(re, im, 'b', 'LineWidth', 1.4);
plot(re, -im, 'b', 'LineWidth', 1.4);
plot(-1, 0, 'rx', 'MarkerSize', 12, 'LineWidth', 2);
grid on;
xlim([-15 15]);
ylim([-15 15]);
xlabel('Re W(j\omega)');
ylabel('Im W(j\omega)');
title('Найквист: команда nyquist');
hold off;

subplot(1,2,2);
hold on;
plot(real(Gcontour), imag(Gcontour), 'b', 'LineWidth', 1.4);
plot(-1, 0, 'rx', 'MarkerSize', 12, 'LineWidth', 2);
grid on;
xlim([-15 15]);
ylim([-15 15]);
xlabel('Re W(s)');
ylabel('Im W(s)');
title(sprintf('Обобщённый контур: N = %d, Z = %d', nClockwise, nZ));
hold off;

sgtitle('Годограф Найквиста разомкнутой системы', 'Color', 'k');
set(findall(fig, 'Type', 'axes'), 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.78 0.78 0.78]);
set(findall(fig, 'Type', 'text'), 'Color', 'k');
exportgraphics(fig, fullfile(plotDir, '01_nyquist.png'), 'Resolution', 180);
close(fig);

% Критерий Михайлова
wm = linspace(0, 8, 5000);
D = polyval(denClosed, 1i*wm);
phi = unwrap(angle(D))*180/pi;

fig = figure('Color', 'w', 'Position', [100 100 1300 540]);

subplot(1,2,1);
plot(real(D), imag(D), 'b', 'LineWidth', 1.7);
hold on;
plot(real(D(1)), imag(D(1)), 'ro', 'MarkerFaceColor', 'r');
grid on;
xlim([-130 20]);
ylim([-1100 40]);
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова');
hold off;

subplot(1,2,2);
plot(wm, phi, 'b', 'LineWidth', 1.7);
grid on;
xlabel('Частота, рад/с');
ylabel('Аргумент D(j\omega), град');
title('Изменение аргумента');

sgtitle('Критерий Михайлова: замкнутая система неустойчива', 'Color', 'k');
set(findall(fig, 'Type', 'axes'), 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.78 0.78 0.78]);
set(findall(fig, 'Type', 'text'), 'Color', 'k');
exportgraphics(fig, fullfile(plotDir, '02_mikhailov.png'), 'Resolution', 180);
close(fig);

% Переходные процессы
simulationTime = 15;
t = linspace(0, simulationTime, 2500);
yOpen = step(Wopen, t);
yClosed = step(Wclosed, t);

fig = figure('Color', 'w', 'Position', [100 100 1300 540]);

subplot(1,2,1);
plot(t, yOpen, 'b', 'LineWidth', 1.7);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Разомкнутая: незатухающие колебания');

subplot(1,2,2);
plot(t, yClosed, 'r', 'LineWidth', 1.7);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Замкнутая: нарастающие колебания');

sgtitle('Переходные процессы при единичном ступенчатом входе', 'Color', 'k');
set(findall(fig, 'Type', 'axes'), 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.78 0.78 0.78]);
set(findall(fig, 'Type', 'text'), 'Color', 'k');
exportgraphics(fig, fullfile(plotDir, '03_step.png'), 'Resolution', 180);
close(fig);
