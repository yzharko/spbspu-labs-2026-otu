clear;
clc;
close all;

k = 5;
a = 0.1;
Go = tf(k, [1 a 0]);
sigma_req = 10;
t_p_req = 8;
settling_band = 0.02;

G_closed = feedback(Go, 1);
S = stepinfo(G_closed, 'SettlingTimeThreshold', settling_band);
p = pole(G_closed);
fprintf('Исходная система\n');
fprintf('Полюс %.4f %+.4fj\n', [real(p).'; imag(p).']);
fprintf('Устойчивость = %d, t_п = %.4f с, sigma = %.2f %%, ошибка = %.4f\n\n', ...
    isstable(G_closed), S.SettlingTime, S.Overshoot, dcgain(feedback(1, Go)));

Go_delayed = Go;
Go_delayed.InputDelay = 0.1;
Go_scan = pade(Go_delayed, 2);
t_scan = (0:0.01:50).';
K_interval = [0.12 0.28];

for dK = [0.04 0.01 0.001 0.0001]
    n_trial = round(diff(K_interval)/dK) + 1;
    K_trial = linspace(K_interval(1), K_interval(2), n_trial);
    delta = arrayfun(@(K) peakDifference(K, Go_scan, t_scan), K_trial);
    j = find(delta(1:end-1) <= 0 & delta(2:end) >= 0, 1);
    K_interval = K_trial(j:j+1);
end
[~, i_cr] = min(abs(delta));
Kcr = K_trial(i_cr);

K_plot = [0.12 0.19 Kcr 0.21 0.28];
y_scan = zeros(numel(t_scan), numel(K_plot));
for i = 1:numel(K_plot)
    y_scan(:,i) = step(feedback(K_plot(i)*Go_scan, 1), t_scan);
end
y_cr = y_scan(:,3);
peak_idx = find(islocalmax(y_cr) & y_cr > 1);
peak_idx = peak_idx(3:4);
Tcr = diff(t_scan(peak_idx));
Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;
fprintf('Зиглер — Николс с запаздыванием %.2f с\n', Go_delayed.InputDelay);
fprintf('Интервал подбора K_кр [%.4f, %.4f]\n', K_interval);
fprintf('Время пиков = %.2f и %.2f с\n', t_scan(peak_idx));
fprintf('K_кр = %.4f, T_кр = %.2f с\n', Kcr, Tcr);
fprintf('Kp = %.6f, Ti = %.4f с, Td = %.4f с\n', Kp, Ti, Td);

figure;
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
curves = plot(t_scan, y_scan, 'LineWidth', 1.4);
curves(3).LineWidth = 2;
grid on;
title('Отклики при разных усилениях П-регулятора');
xlabel('Время, с');
ylabel('y(t)');
legend(compose('K = %.4g', K_plot), 'Location', 'best');

nexttile;
plot(t_scan, y_cr, 'LineWidth', 1.4);
hold on;
plot(t_scan(peak_idx), y_cr(peak_idx), 'o', 'LineWidth', 1.4);
xline(t_scan(peak_idx), ':');
grid on;
xlim([0 30]);
title(sprintf('Критические колебания, T_{кр} = %.2f с', Tcr));
xlabel('Время, с');
ylabel('y(t)');

C = pid(Kp, Kp/Ti, Kp*Td);
G_loop = C*Go;
G_pid = feedback(G_loop, 1);
Sp = stepinfo(G_pid, 'SettlingTimeThreshold', settling_band);
fprintf('C(s) = %.6f + %.6f/s + %.6f*s\n', C.Kp, C.Ki, C.Kd);
fprintf('t_п = %.4f с (<= %g с: %d), sigma = %.2f %% (<= %g %%: %d), ошибка = %.4f\n\n', ...
    Sp.SettlingTime, t_p_req, Sp.SettlingTime <= t_p_req, ...
    Sp.Overshoot, sigma_req, Sp.Overshoot <= sigma_req, dcgain(feedback(1, G_loop)));

Ca = pidtune(Go, 'PID');
Ga_loop = Ca*Go;
G_auto = feedback(Ga_loop, 1);
Sa = stepinfo(G_auto, 'SettlingTimeThreshold', settling_band);
fprintf('pidtune по умолчанию: t_п = %.4f с, sigma = %.2f %%\n\n', ...
    Sa.SettlingTime, Sa.Overshoot);

wc_start = -log(settling_band)/t_p_req;
opts = pidtuneOptions('PhaseMargin', 90);
wc_selected = NaN;
for wc = wc_start*sqrt(2).^(0:6)
    C_trial = pidtune(Go, 'PID', wc, opts);
    loop_trial = C_trial*Go;
    G_trial = feedback(loop_trial, 1);
    S_trial = stepinfo(G_trial, 'SettlingTimeThreshold', settling_band);
    fprintf('wc = %.4f рад/с, t_п = %.4f с, sigma = %.2f %%\n', ...
        wc, S_trial.SettlingTime, S_trial.Overshoot);
    if isstable(G_trial) && S_trial.SettlingTime <= t_p_req && S_trial.Overshoot <= sigma_req
        Ca = C_trial;
        Ga_loop = loop_trial;
        G_auto = G_trial;
        Sa = S_trial;
        wc_selected = wc;
        break;
    end
end

if isnan(wc_selected)
    warning('В проверенном диапазоне подходящая настройка pidtune не найдена.');
    auto_label = 'pidtune по умолчанию';
else
    auto_label = 'pidtune с заданной частотой';
    fprintf('Выбранная целевая частота %.4f рад/с\n', wc_selected);
end
fprintf('%s\n', auto_label);
fprintf('Kp = %.8g, Ki = %.8g, Kd = %.8g\n', Ca.Kp, Ca.Ki, Ca.Kd);
fprintf('t_п = %.4f с (<= %g с: %d), sigma = %.2f %% (<= %g %%: %d), ошибка = %.4f\n\n', ...
    Sa.SettlingTime, t_p_req, Sa.SettlingTime <= t_p_req, ...
    Sa.Overshoot, sigma_req, Sa.Overshoot <= sigma_req, dcgain(feedback(1, Ga_loop)));

[Gm, Pm] = margin(G_loop);
[Gma, Pma, ~, Wc_actual] = margin(Ga_loop);
fprintf('Запасы по усилению и по фазе\n');
fprintf('Зиглер — Николс: %.2f дБ, %.2f град.\n', 20*log10(Gm), Pm);
fprintf('Автонастройка: %.2f дБ, %.2f град., частота среза %.4f рад/с\n', ...
    20*log10(Gma), Pma, Wc_actual);

figure;
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
t0 = linspace(0, 1.1*S.SettlingTime, 2000);
plot(t0, step(G_closed, t0), 'LineWidth', 1.4);
grid on;
title('Исходная замкнутая система');
xlabel('Время, с');
ylabel('y(t)');

nexttile;
t = linspace(0, 1.1*max([Sp.SettlingTime, Sa.SettlingTime, t_p_req]), 2000);
plot(t, step(G_pid, t), t, step(G_auto, t), 'LineWidth', 1.4);
grid on;
title('Замкнутая система с ПИД-регулятором');
xlabel('Время, с');
ylabel('y(t)');
legend('Зиглер — Николс', auto_label, 'Location', 'best');

function delta = peakDifference(K, G, t)
    y = step(feedback(K*G, 1), t);
    peaks = y(islocalmax(y) & y > 1);
    delta = peaks(4) - peaks(3);
end
