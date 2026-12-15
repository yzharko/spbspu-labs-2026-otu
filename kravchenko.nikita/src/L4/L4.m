clear;
clc;
close all;

% Передаточные функции
syms s
Dopen = 5 * s^4 + sym(1)/10 * s^3 + 2 * s^2 + 2 * s + 1;
Wopen = 100 / Dopen;
Wclosed = simplifyFraction(Wopen / (1 + Wopen), "Expand", true);
Dclosed = expand(Dopen + 100);

polyDopen = sym2poly(Dopen);
polyDclosed = sym2poly(Dclosed);
sysOpen = tf(100, polyDopen);
sysClosed = feedback(sysOpen, 1);

showResult('Передаточная функция замкнутой системы:', Wclosed);
showResult('Характеристический полином замкнутой системы:', Dclosed);

% Критерий Гурвица
[matrixOpen, deltaOpen] = hurwitzMinors4(polyDopen);
[matrixClosed, deltaClosed] = hurwitzMinors4(polyDclosed);
showResult('Матрица Гурвица разомкнутой системы:', matrixOpen);
showResult('Матрица Гурвица замкнутой системы:', matrixClosed);

minorNumber = (1:4).';
summary = table(minorNumber, deltaOpen, deltaClosed, 'VariableNames', {'Minor', 'OpenLoop', 'ClosedLoop'});
disp(summary);

% Частотные критерии
wNyquist = [0, logspace(-4, 3, 3000)];
figNyquist = figure('Name', 'Найквист', 'Color', 'w');
nyquist(sysOpen, wNyquist);
grid on;

clockwiseTurns = countClockwiseTurns(sysOpen, wNyquist);
figMikhailov = plotCharacteristicLocus(polyDclosed, linspace(0, 5, 1201), sqrt(20));

% Ступенчатое воздействие и корни полиномов
openTime = 0:0.02:28;
closedTime = 0:0.01:14;
figOpen = plotStepResponse(sysOpen, openTime, 'Разомкнутая система');
figClosed = plotStepResponse(sysClosed, closedTime, 'Замкнутая система');

pOpen = roots(polyDopen);
pClosed = roots(polyDclosed);
showResult('Корни разомкнутой системы:', pOpen);
showResult('Корни замкнутой системы:', pClosed);

rightOpen = nnz(real(pOpen) > 0);
rightClosed = nnz(real(pClosed) > 0);
nyquistRight = rightOpen + clockwiseTurns;
fprintf('Найквист: P = %d, N = %d (по часовой стрелке), Z = %d.\n', rightOpen, clockwiseTurns, nyquistRight);
fprintf('Число правых корней замкнутой системы: %d.\n', rightClosed);

function showResult(label, value)
    disp(label);
    disp(value);
end

function [matrix, minors] = hurwitzMinors4(coefficients)
    a4 = coefficients(1);
    a3 = coefficients(2);
    a2 = coefficients(3);
    a1 = coefficients(4);
    a0 = coefficients(5);

    matrix = [
        a3  a1   0   0
        a4  a2  a0   0
         0  a3  a1   0
         0  a4  a2  a0
    ];

    minors = zeros(4, 1);
    for sizeOfMinor = 1:4
        indices = 1:sizeOfMinor;
        minors(sizeOfMinor) = det(matrix(indices, indices));
    end
end

function turns = countClockwiseTurns(system, frequencies)
    response = squeeze(freqresp(system, frequencies));
    positiveBranch = response(:);
    negativeBranch = conj(flipud(positiveBranch(2:end)));
    contour = [0; negativeBranch; positiveBranch; 0];

    phase = unwrap(angle(1 + contour));
    phaseChange = phase(end) - phase(1);
    turns = -round(phaseChange / (2*pi));
end

function window = plotCharacteristicLocus(coefficients, frequencies, crossingFrequency)
    locus = polyval(coefficients, 1i * frequencies);
    realPart = real(locus);
    imaginaryPart = imag(locus);
    crossing = real(polyval(coefficients, 1i * crossingFrequency));

    window = figure('Name', 'Михайлов', 'Color', 'w');
    plot(realPart, imaginaryPart, 'LineWidth', 1.4);
    target = gca;
    hold(target, 'on');
    yline(target, 0, 'k-', 'HandleVisibility', 'off');

    plot(target, realPart(1), imaginaryPart(1), 'go', 'MarkerFaceColor', 'g');
    plot(target, crossing, 0, 'ko', 'MarkerFaceColor', 'k');
    plot(target, realPart(end), imaginaryPart(end), 'rs', 'MarkerFaceColor', 'r');
    text(target, realPart(1), -0.5, '  \omega = 0');
    text(target, crossing, 0.55, '\omega = \surd20', 'HorizontalAlignment', 'center');
    text(target, realPart(end), -2.35, '\omega = 5', 'HorizontalAlignment', 'right');

    xlabel(target, 'Re D(j\omega)');
    ylabel(target, 'Im D(j\omega)');
    title(target, 'Кривая Михайлова D(j\omega)');
    xlim(target, [0 3300]);
    ylim(target, [-3 4]);
    grid(target, 'on');
    box(target, 'on');
    hold(target, 'off');
end

function window = plotStepResponse(system, timeGrid, label)
    window = figure('Name', label, 'Color', 'w');
    [values, times] = step(system, timeGrid);
    plot(times, values, 'LineWidth', 1.3);

    target = gca;
    title(target, label);
    xlabel(target, 'Время, с');
    ylabel(target, 'Выход y(t)');
    xlim(target, [times(1), times(end)]);
    grid(target, 'on');
    box(target, 'on');
end
