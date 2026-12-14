clc;
clear;
close all;

s = tf('s');
K = 200;
T = 0.2;
M_limit = 1.5;
sigma_limit = 37;

W_open = K / (s * (T * s + 1));
W_closed = feedback(W_open, 1);

opts = {'SettlingTimeThreshold', 0.02};
info_open = stepinfo(W_closed, opts{:});
M_open = norm(W_closed, inf);
[~, pm_open, ~, wc_open] = margin(W_open);

fprintf('Полюса исходной замкнутой системы:\n');
disp(pole(W_closed));
if isstable(W_closed)
    fprintf('Исходная замкнутая система устойчива.\n');
else
    fprintf('Исходная замкнутая система неустойчива!\n');
end
fprintf('Параметры исходной САУ:\n');
fprintf('  Частота среза w_с0 = %.2f рад/с, запас по фазе = %.2f град\n', wc_open, pm_open);
fprintf('  Tпп = %.4f с, перерегулирование = %.2f %%, M = %.4f\n\n', ...
    info_open.SettlingTime, info_open.Overshoot, M_open);

figure('Name', 'Переходная характеристика исходной САУ', 'Color', 'w');
step(W_closed);
grid on;
xlabel('Время, с');
ylabel('Амплитуда');
title('Переходная характеристика исходной замкнутой системы');

gamma_required = asind(1 / M_limit);
wc_trials = 10:1:150;
best_time = Inf;

fprintf('Подбор частоты среза (M <= %.2f, перерегулирование <= %.0f %%):\n', M_limit, sigma_limit);
for wc_trial = wc_trials
    [mag, phase] = bode(W_open, wc_trial);
    phase_lead = gamma_required - (180 + phase);
    alpha = (1 + sind(phase_lead)) / (1 - sind(phase_lead));

    T2_trial = 1 / (wc_trial * sqrt(alpha));
    T1_trial = alpha * T2_trial;
    K_trial = 1 / (mag * sqrt(alpha));

    W_ku_trial = K_trial * (T1_trial * s + 1) / (T2_trial * s + 1);
    W_closed_trial = feedback(W_open * W_ku_trial, 1);
    info_trial = stepinfo(W_closed_trial, opts{:});
    M_trial = norm(W_closed_trial, inf);
    fits = isstable(W_closed_trial) && M_trial <= M_limit && ...
        info_trial.Overshoot <= sigma_limit;

    fprintf('  wc = %6.2f: Tпп = %.4f с, перерегулирование = %5.2f %%, M = %.4f, подходит: %d\n', ...
        wc_trial, info_trial.SettlingTime, info_trial.Overshoot, M_trial, fits);
    if fits && info_trial.SettlingTime < best_time
        wc = wc_trial;
        best_time = info_trial.SettlingTime;
        T1 = T1_trial;
        T2 = T2_trial;
        K_ku = K_trial;
        W_ku = W_ku_trial;
    end
end

fprintf('\nВыбрана частота среза w_с = %.2f рад/с\n', wc);
fprintf('Параметры ПКУ: K = %.4f, T1 = %.6f с, T2 = %.6f с\n', K_ku, T1, T2);
fprintf('Частоты сопряжения ПКУ: w_z = %.2f рад/с, w_p = %.2f рад/с\n\n', 1/T1, 1/T2);
disp('Передаточная функция ПКУ W_ку(s):');
disp(W_ku);

W_desired = minreal(W_open * W_ku);

figure('Name', 'ЛАЧХ и ЛФЧХ разомкнутых систем', 'Color', 'w');
bode_opts = bodeoptions('cstprefs');
bode_opts.Grid = 'on';
bode_opts.Title.String = 'Частотные характеристики разомкнутых систем';
bode_opts.XLabel.String = 'Частота, рад/с';
bode_opts.YLabel.String = {'Амплитуда, дБ', 'Фаза, град'};
bodeplot(W_open, 'b--', W_desired, 'r-', W_ku, 'g:', bode_opts);
legend('Исходная W_0', 'Желаемая W_{жел}', 'ПКУ W_{ку}', 'Location', 'best');

w = logspace(0, 4, 1000);
L_open_asym = 20*log10(K ./ w) - 20*max(0, log10(T * w));
L_des_asym  = 20*log10(K * K_ku ./ w) - 20*max(0, log10(T * w)) ...
    + 20*max(0, log10(T1 * w)) - 20*max(0, log10(T2 * w));
L_ku_asym   = L_des_asym - L_open_asym;

figure('Name', 'Асимптотические ЛАЧХ и метод вычитания', 'Color', 'w');
subplot(2, 1, 1);
semilogx(w, L_open_asym, 'b--', w, L_des_asym, 'r-', 'LineWidth', 1.3);
grid on;
ylabel('Амплитуда L, дБ');
title('Асимптотические ЛАЧХ исходной и желаемой систем');
legend('Исходная L_0', 'Желаемая L_{жел}', 'Location', 'southwest');

subplot(2, 1, 2);
semilogx(w, L_ku_asym, 'g-', 'LineWidth', 1.3);
grid on;
xlabel('Частота, рад/с');
ylabel('Амплитуда L_{ку}, дБ');
title('ЛАЧХ ПКУ как результат вычитания: L_{ку} = L_{жел} - L_0');
legend('ПКУ L_{ку}', 'Location', 'northwest');

W_cl_corr = feedback(W_desired, 1);
info_corr = stepinfo(W_cl_corr, opts{:});
M_corr = norm(W_cl_corr, inf);
[~, pm_corr, ~, wc_corr] = margin(W_desired);

fprintf('Показатели качества до и после коррекции:\n');
fprintf('%-24s %10s %10s\n', '', 'до', 'после');
fprintf('%-24s %10.2f %10.2f\n', 'Частота среза, рад/с', wc_open, wc_corr);
fprintf('%-24s %10.2f %10.2f\n', 'Запас по фазе, град', pm_open, pm_corr);
fprintf('%-24s %10.4f %10.4f\n', 'Tпп, с', info_open.SettlingTime, info_corr.SettlingTime);
fprintf('%-24s %10.2f %10.2f\n', 'Перерегулирование, %', info_open.Overshoot, info_corr.Overshoot);
fprintf('%-24s %10.4f %10.4f\n', 'M', M_open, M_corr);
fprintf('Требования (M <= %.1f, sigma <= %d %%) выполнены: %s\n', ...
    M_limit, sigma_limit, string(M_corr <= M_limit && info_corr.Overshoot <= sigma_limit));

figure('Name', 'Переходные характеристики замкнутых систем', 'Color', 'w');
step(W_closed, 'b--', W_cl_corr, 'r-');
grid on;
xlabel('Время, с');
ylabel('Амплитуда');
legend('Исходная система', 'Скорректированная система', 'Location', 'best');
title('Переходные характеристики замкнутых систем до и после коррекции');

figure('Name', 'ЛАЧХ и ЛФЧХ замкнутой системы', 'Color', 'w');
bode_opts_cl = bodeoptions('cstprefs');
bode_opts_cl.Grid = 'on';
bode_opts_cl.Title.String = 'Частотные характеристики замкнутой скорректированной системы';
bode_opts_cl.XLabel.String = 'Частота, рад/с';
bode_opts_cl.YLabel.String = {'Амплитуда, дБ', 'Фаза, град'};
bodeplot(W_cl_corr, 'r-', bode_opts_cl);
