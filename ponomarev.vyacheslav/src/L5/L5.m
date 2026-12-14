
clc;
clear;
close all;

% Лабораторная работа №5, вариант 15
set(groot, 'defaultFigureColor', 'w');
set(groot, 'defaultAxesColor', 'w');
set(groot, 'defaultAxesXColor', 'k');
set(groot, 'defaultAxesYColor', 'k');
set(groot, 'defaultTextColor', 'k');
set(groot, 'defaultAxesFontSize', 11);

s = tf('s');
Wopen = 300/(s*(0.2*s + 1)*(0.01*s + 1));
Wclosed = feedback(Wopen, 1);
Mreq = 1.3;
sigmaReq = 27;
phaseReq = asind(1/Mreq);

scriptDir = fileparts(mfilename('fullpath'));
plotDir = fullfile(scriptDir, 'plots');

% Исходная система
pOriginal = pole(Wclosed);
Doriginal = [0.002 0.21 1 300];
deltaOriginal = [Doriginal(2), Doriginal(2)*Doriginal(3) - Doriginal(1)*Doriginal(4)];
deltaOriginal(3) = Doriginal(4)*deltaOriginal(2);

fprintf('ЛР №5, вариант 15\n');
fprintf('Wисх(s) = 300/[s(0.2s + 1)(0.01s + 1)]\n');
fprintf('Требования: M <= %.2f, sigma <= %.1f%%, Tпп не задано\n\n', Mreq, sigmaReq);
fprintf('Характеристический полином исходной замкнутой САУ: 0.002s^3 + 0.21s^2 + s + 300\n');
fprintf('Гурвиц: Delta1 = %.6g, Delta2 = %.6g, Delta3 = %.6g\n', deltaOriginal);
fprintf('Корни исходной замкнутой системы:\n');
disp(pOriginal);
fprintf('Исходная замкнутая система НЕУСТОЙЧИВА. Tпп и sigma не определяются.\n\n');

% Выбор пробного Tпп и частоты среза
TppTrial = [0.30 0.20 0.15 0.12 0.10 0.08 0.07 0.06 0.055 0.052 0.050 0.049 0.048 0.047 0.046 0.045 0.044 0.042 0.040];
wCheck = logspace(-3, 5, 5000);
results = nan(numel(TppTrial), 10);
passes = false(size(TppTrial));
bestTime = inf;
bestIndex = 0;

fprintf('Пробные настройки ПКУ: phiReq = asind(1/M) = %.4f град\n', phaseReq);
fprintf(' Tпп(пробн)    wc       phiку       K         T1        T2         M       sigma     Tпп(факт)    OK\n');

for i = 1:numel(TppTrial)
    wc = pi/TppTrial(i);
    phasePlant = -90 - atand(0.2*wc) - atand(0.01*wc);
    phaseBase = 180 + phasePlant;
    phiLead = phaseReq - phaseBase;

    if phiLead <= 0 || phiLead >= 85
        continue;
    end

    alpha = (1 + sind(phiLead))/(1 - sind(phiLead));
    T2 = 1/(wc*sqrt(alpha));
    T1 = alpha*T2;

    magPlantWc = 300/(wc*sqrt(1 + (0.2*wc)^2)*sqrt(1 + (0.01*wc)^2));
    LplantWc = 20*log10(magPlantWc);
    LleadWc = 10*log10((1 + (T1*wc)^2)/(1 + (T2*wc)^2));
    LK = -LplantWc - LleadWc;
    K = 10^(LK/20);

    WcompTry = K*tf([T1 1], [T2 1]);
    WopenTry = WcompTry*Wopen;
    WclosedTry = feedback(WopenTry, 1);

    if any(real(pole(WclosedTry)) >= -1e-8)
        continue;
    end

    Htry = squeeze(freqresp(WclosedTry, wCheck));
    Mfact = max(abs(Htry));
    infoTry = stepinfo(WclosedTry, 'SettlingTimeThreshold', 0.02);
    sigmaFact = infoTry.Overshoot;
    TppFact = infoTry.SettlingTime;

    if ~isfinite(TppFact) || ~isfinite(sigmaFact)
        continue;
    end

    passes(i) = Mfact <= Mreq && sigmaFact <= sigmaReq;
    results(i,:) = [TppTrial(i) wc phiLead K T1 T2 Mfact sigmaFact TppFact alpha];

    fprintf(' %10.4f  %7.3f  %8.3f  %8.5f  %8.5f  %8.5f  %7.4f  %8.3f  %10.4f     %d\n', TppTrial(i), wc, phiLead, K, T1, T2, Mfact, sigmaFact, TppFact, passes(i));

    if passes(i) && TppFact < bestTime
        bestTime = TppFact;
        bestIndex = i;
    end
end

if bestIndex == 0
    error('Нет подходящего ПКУ в проверенном диапазоне. Измените TppTrial.');
end

% Итоговые параметры ПКУ и проверка качества
best = results(bestIndex,:);
wc = best(2);
phiLead = best(3);
K = best(4);
T1 = best(5);
T2 = best(6);
alpha = best(10);

Wcomp = K*(T1*s + 1)/(T2*s + 1);
WopenFinal = Wcomp*Wopen;
WclosedFinal = feedback(WopenFinal, 1);

[GM, PM, Wcg, Wcp] = margin(WopenFinal);
infoFinal = stepinfo(WclosedFinal, 'SettlingTimeThreshold', 0.02);
Mfinal = max(abs(squeeze(freqresp(WclosedFinal, wCheck))));

[~, Dfinal] = tfdata(WclosedFinal, 'v');
H = [Dfinal(2) Dfinal(4) 0 0; Dfinal(1) Dfinal(3) Dfinal(5) 0; 0 Dfinal(2) Dfinal(4) 0; 0 Dfinal(1) Dfinal(3) Dfinal(5)];
dH = [det(H(1,1)), det(H(1:2,1:2)), det(H(1:3,1:3)), det(H)];

fprintf('\nИТОГОВОЕ ПКУ (лучшее по Tпп среди проверенных частот)\n');
fprintf('Пробное Tпп = %.5f c, wc = pi/Tпп = %.5f рад/с\n', best(1), wc);
fprintf('Требуемый запас фазы = %.5f град; добавочное опережение = %.5f град\n', phaseReq, phiLead);
fprintf('alpha = T1/T2 = %.6f\n', alpha);
fprintf('T1 = %.8f c; T2 = %.8f c; K = %.8f\n', T1, T2, K);
fprintf('Сопрягающие частоты: wz = 1/T1 = %.5f, wp = 1/T2 = %.5f рад/с\n', 1/T1, 1/T2);
fprintf('Wку(s) = %.8f * (%.8f*s + 1)/(%.8f*s + 1)\n', K, T1, T2);
fprintf('K рассчитано из условия Lисх(wc) + Lзв(wc) + 20log10(K) = 0 дБ\n');
fprintf('Определители Гурвица итоговой системы: %.5g, %.5g, %.5g, %.5g\n', dH);
fprintf('Корни скорректированной замкнутой системы:\n');
disp(pole(WclosedFinal));
fprintf('Запас по фазе PM = %.4f град, фактическая частота среза = %.4f рад/с\n', PM, Wcp);
fprintf('Mфакт = %.5f <= %.2f: %d\n', Mfinal, Mreq, Mfinal <= Mreq);
fprintf('sigmaфакт = %.4f%% <= %.1f%%: %d\n', infoFinal.Overshoot, sigmaReq, infoFinal.Overshoot <= sigmaReq);
fprintf('Tпп факт (полоса 2%%) = %.5f c\n', infoFinal.SettlingTime);

% График 1. Переходные процессы до и после коррекции
fig = figure('Color', 'w', 'Position', [100 100 1300 540]);

tOriginal = linspace(0, 0.7, 2500);
tFinal = linspace(0, 0.45, 2500);
yOriginal = squeeze(step(Wclosed, tOriginal));
yFinal = squeeze(step(WclosedFinal, tFinal));

subplot(1,2,1);
plot(tOriginal, yOriginal, 'r', 'LineWidth', 1.5);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Исходная замкнутая САУ (неустойчива)');

subplot(1,2,2);
plot(tFinal, yFinal, 'b', 'LineWidth', 1.5);
hold on;
plot([tFinal(1) tFinal(end)], [1 1], 'k--', 'LineWidth', 1);
plot([tFinal(1) tFinal(end)], [1.02 1.02], 'k:', 'LineWidth', 1);
plot([tFinal(1) tFinal(end)], [0.98 0.98], 'k:', 'LineWidth', 1);
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Скорректированная замкнутая САУ');

sgtitle('Переходные процессы до и после коррекции', 'Color', 'k');
set(findall(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

axList = findall(fig, 'Type', 'axes');
for j = 1:numel(axList)
    axList(j).Toolbar.Visible = 'off';
end

exportgraphics(fig, fullfile(plotDir, '01_step.png'), 'Resolution', 180);
close(fig);

% График 2. ЛАЧХ и геометрическое вычитание
w = logspace(-1, 4, 3000);
Loriginal = 20*log10(abs(squeeze(freqresp(Wopen, w))));
Ldesired = 20*log10(abs(squeeze(freqresp(WopenFinal, w))));
Lcomp = Ldesired - Loriginal;
LcompAsympt = 20*log10(K) + 20*log10(max(1, w*T1)) - 20*log10(max(1, w*T2));

fig = figure('Color', 'w', 'Position', [100 100 1300 720]);

subplot(2,1,1);
semilogx(w, Loriginal, 'b', 'LineWidth', 1.5);
hold on;
semilogx(w, Ldesired, 'r', 'LineWidth', 1.5);
plot([w(1) w(end)], [0 0], 'k:', 'LineWidth', 1);
plot([wc wc], ylim, 'k--', 'LineWidth', 1);
legend('Исходная', 'Желаемая (скорректированная)', '0 дБ', 'Выбранная wc', 'Location', 'best');
grid on;
xlabel('Частота, рад/с');
ylabel('ЛАЧХ, дБ');
title('Исходная и желаемая ЛАЧХ');

subplot(2,1,2);
semilogx(w, Lcomp, 'b', 'LineWidth', 1.5);
hold on;
semilogx(w, LcompAsympt, 'r--', 'LineWidth', 1.5);
plot([1/T1 1/T1], ylim, 'k:', 'LineWidth', 1);
plot([1/T2 1/T2], ylim, 'k:', 'LineWidth', 1);
legend('Lку = Lж - Lисх', 'Асимптотическая ЛАЧХ ПКУ', '1/T1', '1/T2', 'Location', 'best');
grid on;
xlabel('Частота, рад/с');
ylabel('ЛАЧХ ПКУ, дБ');
title('Геометрическое вычитание и сопрягающие частоты');

sgtitle('Частотный синтез последовательного корректирующего устройства', 'Color', 'k');
set(findall(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

axList = findall(fig, 'Type', 'axes');
for j = 1:numel(axList)
    axList(j).Toolbar.Visible = 'off';
end

exportgraphics(fig, fullfile(plotDir, '02_lach.png'), 'Resolution', 180);
close(fig);

% График 3. ФЧХ и фазовое опережение
phaseOriginal = -90 - atand(0.2*w) - atand(0.01*w);
phaseComp = atand(T1*w) - atand(T2*w);
phaseDesired = phaseOriginal + phaseComp;

fig = figure('Color', 'w', 'Position', [100 100 1300 720]);

subplot(2,1,1);
semilogx(w, phaseOriginal, 'b', 'LineWidth', 1.5);
hold on;
semilogx(w, phaseDesired, 'r', 'LineWidth', 1.5);
plot([w(1) w(end)], [-180 -180], 'k:', 'LineWidth', 1);
legend('Исходная ФЧХ', 'Скорректированная ФЧХ', '-180 град', 'Location', 'best');
grid on;
xlabel('Частота, рад/с');
ylabel('Фаза, град');
title('ФЧХ разомкнутых систем');

subplot(2,1,2);
semilogx(w, phaseComp, 'b', 'LineWidth', 1.5);
hold on;
plot(wc, phiLead, 'ro', 'MarkerFaceColor', 'r');
legend('Фазовое опережение ПКУ', 'Максимум при wc', 'Location', 'best');
grid on;
xlabel('Частота, рад/с');
ylabel('Фаза ПКУ, град');
title('Максимальное фазовое опережение');

sgtitle('Логарифмические фазочастотные характеристики', 'Color', 'k');
set(findall(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

axList = findall(fig, 'Type', 'axes');
for j = 1:numel(axList)
    axList(j).Toolbar.Visible = 'off';
end

exportgraphics(fig, fullfile(plotDir, '03_lfch.png'), 'Resolution', 180);
close(fig);

% График 4. Частотные характеристики итоговой замкнутой системы
HclosedFinal = squeeze(freqresp(WclosedFinal, w));

fig = figure('Color', 'w', 'Position', [100 100 1300 720]);

subplot(2,1,1);
semilogx(w, 20*log10(abs(HclosedFinal)), 'b', 'LineWidth', 1.5);
grid on;
xlabel('Частота, рад/с');
ylabel('ЛАЧХ, дБ');
title(sprintf('Замкнутая САУ: M = %.4f (требуется <= %.2f)', Mfinal, Mreq));

subplot(2,1,2);
semilogx(w, unwrap(angle(HclosedFinal))*180/pi, 'b', 'LineWidth', 1.5);
grid on;
xlabel('Частота, рад/с');
ylabel('Фаза, град');
title('ЛФЧХ скорректированной замкнутой системы');

sgtitle('Частотные характеристики замкнутой САУ', 'Color', 'k');
set(findall(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

axList = findall(fig, 'Type', 'axes');
for j = 1:numel(axList)
    axList(j).Toolbar.Visible = 'off';
end

exportgraphics(fig, fullfile(plotDir, '04_closed_bode.png'), 'Resolution', 180);
close(fig);

% График 5. Подбор частоты среза и проверка требований
valid = isfinite(results(:,9));

fig = figure('Color', 'w', 'Position', [100 100 1300 760]);

subplot(3,1,1);
plot(results(valid,2), results(valid,9), 'bo-', 'LineWidth', 1.3);
hold on;
plot(wc, infoFinal.SettlingTime, 'ro', 'MarkerFaceColor', 'r');
grid on;
ylabel('Tпп, с');
title('Фактическое время регулирования (2%)');

subplot(3,1,2);
plot(results(valid,2), results(valid,7), 'bo-', 'LineWidth', 1.3);
hold on;
plot([min(results(valid,2)) max(results(valid,2))], [Mreq Mreq], 'r--', 'LineWidth', 1.2);
grid on;
ylabel('M');
title('Резонансный пик замкнутой системы');

subplot(3,1,3);
plot(results(valid,2), results(valid,8), 'bo-', 'LineWidth', 1.3);
hold on;
plot([min(results(valid,2)) max(results(valid,2))], [sigmaReq sigmaReq], 'r--', 'LineWidth', 1.2);
grid on;
xlabel('Пробная частота среза, рад/с');
ylabel('Перерегулирование, %');
title('Проверка ограничения на перерегулирование');

sgtitle('Подбор частоты среза по требованиям варианта 15', 'Color', 'k');
set(findall(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.7 0.7 0.7]);

axList = findall(fig, 'Type', 'axes');
for j = 1:numel(axList)
    axList(j).Toolbar.Visible = 'off';
end

exportgraphics(fig, fullfile(plotDir, '05_tuning.png'), 'Resolution', 180);
close(fig);
