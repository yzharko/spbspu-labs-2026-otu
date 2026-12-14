clear;
clc;
close all;

plantGain = 50;
plantTimes = [0.2 0.1 0.04];
settlingLimit = 0.5;
peakLimit = 1.2;
overshootLimit = 20;
settlingBand = 0.02;
time = (0:0.0005:6).';

plantDen = conv([1 0], conv([plantTimes(1) 1], ...
    conv([plantTimes(2) 1], [plantTimes(3) 1])));
plant = tf(plantGain, plantDen);
originalClosed = feedback(plant, 1, -1);

a = plantDen;
a(end) = a(end) + plantGain;
hurwitz = [a(2) a(4) 0 0
           a(1) a(3) a(5) 0
           0 a(2) a(4) 0
           0 a(1) a(3) a(5)];
hurwitzMinors = arrayfun(@(n) det(hurwitz(1:n, 1:n)), 1:4);
fprintf('Исходная замкнутая САУ\n');
fprintf('Характеристический полином: %s\n', poly2str(a, 's'));
fprintf('Главные миноры Гурвица: %.6g, %.6g, %.6g, %.6g\n', hurwitzMinors);
fprintf('Полюса:\n');
disp(pole(originalClosed));

initialCutoff = pi / settlingLimit;
phaseTarget = asind(1 / peakLimit);
finalCutoff = 4.12;
finalZeroTime = 0.267;
finalPoleTime = 0.0005;

[initialZeroTime, initialPoleTime] = centeredLead(plantTimes, initialCutoff, phaseTarget);
[shiftedZeroTime, shiftedPoleTime] = centeredLead(plantTimes, finalCutoff, phaseTarget);

initial = evaluateLead(plant, initialCutoff, initialZeroTime, initialPoleTime, time, settlingBand);
shifted = evaluateLead(plant, finalCutoff, shiftedZeroTime, shiftedPoleTime, time, settlingBand);
selected = evaluateLead(plant, finalCutoff, finalZeroTime, finalPoleTime, time, settlingBand);
trials = [initial shifted selected];
trialNames = {'При pi/Tпп', 'Сдвиг частоты среза', 'Подбор T1 и T2'};

fprintf('\nПодбор ПКУ\n');
fprintf('Исходный ориентир по запасу фазы: %.3f град\n', phaseTarget);
for k = 1:numel(trials)
    trial = trials(k);
    fprintf('%s: wc = %.5f, T1 = %.6f, T2 = %.6f, K = %.8f\n', ...
        trialNames{k}, trial.cutoff, trial.zeroTime, trial.poleTime, trial.gain);
    fprintf('  Tпп = %.4f с, M = %.5f, сигма = %.3f %%\n', trial.quality);
end

fprintf('\nПараметры выбранного ПКУ\n');
fprintf('Частоты сопряжения: %.5f и %.5f рад/с\n', ...
    1 / selected.zeroTime, 1 / selected.poleTime);
fprintf('Частота максимума фазового опережения: %.5f рад/с\n', ...
    1 / sqrt(selected.zeroTime * selected.poleTime));
fprintf('На частоте среза Lисх = %.5f дБ, вклад звена без K = %.5f дБ\n', ...
    selected.plantLevel, selected.leadLevel);
fprintf('20*lg(K) = %.5f дБ, K = %.8f\n', ...
    -selected.plantLevel - selected.leadLevel, selected.gain);
fprintf('Передаточная функция ПКУ:\n');
disp(selected.compensator);

originalMargins = allmargin(plant);
correctedMargins = allmargin(selected.openLoop);
originalQuality = quality(originalClosed, time, settlingBand);
comparison = table([isstable(originalClosed); isstable(selected.closedLoop)], ...
    [originalMargins.PMFrequency; correctedMargins.PMFrequency], ...
    [originalMargins.PhaseMargin; correctedMargins.PhaseMargin], ...
    [originalQuality(1); selected.quality(1)], [originalQuality(2); selected.quality(2)], ...
    [originalQuality(3); selected.quality(3)], ...
    'VariableNames', {'Stable', 'Cutoff_rad_s', 'PhaseMargin_deg', 'Tpp_s', 'M', 'Overshoot_pct'}, ...
    'RowNames', {'Исходная', 'Скорректированная'});

fprintf('\nСравнение до и после коррекции. NaN означает, что показатель не определён.\n');
disp(comparison);
fprintf('Полюса скорректированной замкнутой САУ:\n');
disp(pole(selected.closedLoop));

assert(isstable(selected.closedLoop) && ...
    all(selected.quality <= [settlingLimit peakLimit overshootLimit]), ...
    'Скорректированная система не выполняет требования варианта.');
assert(abs(20 * log10(abs(evalfr(selected.openLoop, 1i * finalCutoff)))) < 1e-8, ...
    'Уровень разомкнутой скорректированной системы на частоте среза отличается от 0 дБ.');

plotTime = time(time <= 1.5);
figure('Name', 'Переходные характеристики');
tiles = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tiles, 'Отклики замкнутых систем на единичную ступеньку');
ax = nexttile(tiles);
drawStep(ax, originalClosed, plotTime, 'Исходная САУ');
ax = nexttile(tiles);
drawStep(ax, selected.closedLoop, plotTime, 'Скорректированная САУ');
yline(ax, 1 - settlingBand, ':');
yline(ax, 1 + settlingBand, ':');
xline(ax, settlingLimit, '--');

omega = logspace(-2, 4, 2401).';
[originalLevel, originalPhase] = frequencyCurves(plant, omega);
[desiredLevel, desiredPhase] = frequencyCurves(selected.openLoop, omega);
drawFrequency('Частотные характеристики разомкнутых систем', omega, ...
    [originalLevel desiredLevel], [originalPhase desiredPhase], {'Исходная', 'Желаемая'});

asymptoticPlant = 20 * log10(plantGain) - 20 * log10(omega) ...
    - 20 * sum(log10(max(1, omega * plantTimes)), 2);
asymptoticDesired = asymptoticPlant + 20 * log10(selected.gain) ...
    + 20 * log10(max(1, omega * selected.zeroTime)) ...
    - 20 * log10(max(1, omega * selected.poleTime));
asymptoticLead = asymptoticDesired - asymptoticPlant;

figure('Name', 'Геометрическое вычитание ЛАЧХ');
ax = axes;
semilogx(ax, omega, [asymptoticPlant asymptoticDesired asymptoticLead], 'LineWidth', 1.4);
grid(ax, 'on');
xlabel(ax, '\omega, рад/с');
ylabel(ax, 'L, дБ');
title(ax, 'Асимптотические ЛАЧХ исходной системы, желаемой системы и ПКУ');
legend(ax, 'Исходная', 'Желаемая', 'ПКУ', 'Location', 'best');

[closedLevel, closedPhase] = frequencyCurves(selected.closedLoop, omega);
drawFrequency('Частотные характеристики скорректированной замкнутой САУ', ...
    omega, closedLevel, closedPhase, {});

function [zeroTime, poleTime] = centeredLead(plantTimes, cutoff, phaseTarget)
    plantPhaseMargin = 90 - sum(atand(cutoff * plantTimes));
    phaseLead = phaseTarget - plantPhaseMargin;
    alpha = (1 + sind(phaseLead)) / (1 - sind(phaseLead));
    poleTime = 1 / (cutoff * sqrt(alpha));
    zeroTime = alpha * poleTime;
end

function result = evaluateLead(plant, cutoff, zeroTime, poleTime, time, settlingBand)
    lead = tf([zeroTime 1], [poleTime 1]);
    result.cutoff = cutoff;
    result.zeroTime = zeroTime;
    result.poleTime = poleTime;
    result.plantLevel = 20 * log10(abs(evalfr(plant, 1i * cutoff)));
    result.leadLevel = 20 * log10(abs(evalfr(lead, 1i * cutoff)));
    result.gain = 10^(-(result.plantLevel + result.leadLevel) / 20);
    result.compensator = result.gain * lead;
    result.openLoop = result.compensator * plant;
    result.closedLoop = feedback(result.openLoop, 1, -1);
    result.quality = quality(result.closedLoop, time, settlingBand);
end

function values = quality(system, time, settlingBand)
    if ~isstable(system)
        values = [NaN NaN NaN];
        return;
    end

    y = step(system, time);
    info = stepinfo(y, time, dcgain(system), 'SettlingTimeThreshold', settlingBand);
    peak = getPeakGain(system, 1e-6);
    values = [info.SettlingTime peak info.Overshoot];
end

function drawStep(ax, system, time, caption)
    plot(ax, time, step(system, time), 'LineWidth', 1.4);
    grid(ax, 'on');
    xlabel(ax, 't, с');
    ylabel(ax, 'y(t)');
    title(ax, caption);
end

function [level, phase] = frequencyCurves(system, omega)
    [magnitude, phaseDegrees] = bode(system, omega);
    level = 20 * log10(magnitude(:));
    phase = phaseDegrees(:);
end

function drawFrequency(caption, omega, level, phase, labels)
    figure('Name', caption);
    tiles = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tiles, caption);
    ax = nexttile(tiles);
    semilogx(ax, omega, level, 'LineWidth', 1.4);
    grid(ax, 'on');
    xlabel(ax, '\omega, рад/с');
    ylabel(ax, 'L, дБ');

    if ~isempty(labels)
        yline(ax, 0, ':', 'HandleVisibility', 'off');
        legend(ax, labels, 'Location', 'best');
    end

    ax = nexttile(tiles);
    semilogx(ax, omega, phase, 'LineWidth', 1.4);
    grid(ax, 'on');
    xlabel(ax, '\omega, рад/с');
    ylabel(ax, 'φ, град', 'Interpreter', 'none');
end
