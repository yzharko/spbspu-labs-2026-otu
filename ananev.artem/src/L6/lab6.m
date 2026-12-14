clear;
clc;
close all;


s = tf('s');
Go = 1 / (s * (s + 2) * (s + 10));
sigma_req = 10;
t_p_req = 1.0;

%% 1. Оценка исходной ЗАМКНУТОЙ системы
G_closed = feedback(Go, 1);
S = stepinfo(G_closed);
err_orig = dcgain(feedback(1, Go));
[Gm_o, Pm_o, ~, Wcp_o] = margin(Go);

fprintf('=== 1. Оценка исходной замкнутой системы ===\n');
fprintf('Полюса: '); fprintf('%.4f  ', pole(G_closed)); fprintf('\n');
fprintf('Устойчивость: %d\n', isstable(G_closed));
fprintf('t_п = %.4f c, sigma = %.2f %%, ошибка = %.4f\n', ...
        S.SettlingTime, S.Overshoot, err_orig);
fprintf('Запасы: Gm = %.2f дБ, Pm = %.2f град (w_c = %.4f рад/с)\n\n', ...
        20*log10(Gm_o), Pm_o, Wcp_o);

%% 2. Настройка ПИД методом Зиглера-Николса
[Kcr, ~, Wcg, ~] = margin(Go);
Tcr = 2*pi / Wcg;
Kp_second_method = 0.6 * Kcr;
Ti_second_method = 0.5 * Tcr;
Td_second_method = 0.125 * Tcr;

Kp = Kp_second_method;
Ti = Ti_second_method;
Td = Td_second_method;
Ki = Kp / Ti;
Kd = Kp * Td;

fprintf('=== 2. Настройка ПИД методом Зиглера-Николса (Метод 2) ===\n');
fprintf('Метод 2: K_кр = %.4f, T_кр = %.4f c (w_кр = %.4f рад/с)\n', Kcr, Tcr, Wcg);
fprintf('         Kp = %.4f, Ti = %.4f c, Td = %.4f c\n\n', Kp, Ti, Td);

figure('Name', 'Критические колебания', 'Color', 'w');
t_cr = 0:0.005:10;
plot(t_cr, step(feedback(Kcr * Go, 1), t_cr), 'b-', 'LineWidth', 1.3);
grid on;
title('Реакция замкнутой системы с П-регулятором при K_p = K_{кр}');
xlabel('t, с'); ylabel('h(t)');

%% 3. Оценка системы с ПИД регулятором
C = pid(Kp, Ki, Kd);
W_closed_zn = feedback(C * Go, 1);
Sp = stepinfo(W_closed_zn);
err_zn = dcgain(feedback(1, C * Go));
[Gm_zn, Pm_zn, ~, Wcp_zn] = margin(C * Go);

fprintf('=== 3. Оценка системы с ПИД-регулятором (Зиглер-Николс) ===\n');
fprintf('C(s) = %.4f + %.4f/s + %.4f*s\n', Kp, Ki, Kd);
fprintf('t_п = %.4f c (Соблюдение требования <= %.1f: %d), sigma = %.2f %% (Соблюдение требования <= %d: %d), ошибка = %.4f\n\n', ...
        Sp.SettlingTime, t_p_req, Sp.SettlingTime <= t_p_req, ...
        Sp.Overshoot, sigma_req, Sp.Overshoot <= sigma_req, err_zn);

figure('Name', 'Исходная система vs ПИД (Зиглер-Николс)', 'Color', 'w');
t_cmp1 = 0:0.01:20;
plot(t_cmp1, step(G_closed, t_cmp1), 'b-', 'LineWidth', 1.3); hold on;
plot(t_cmp1, step(W_closed_zn, t_cmp1), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5);
yline(1, 'k:');
grid on;
title('Реакция замкнутой системы до и после введения ПИД-регулятора');
xlabel('t, с'); ylabel('h(t)');
legend('Исходная W_{замк}', 'С ПИД-регулятором (З-Н)', 'Location', 'best');

%% 4. Автоматическая настройка с помощью pidtune
wc_list = 2:0.5:15;
pm_list = 45:5:85;
best_score = inf; best_t = inf; Ca = []; best_wc = NaN; best_pm = NaN;
for wc = wc_list
    for pm = pm_list
        try
            Ct = pidtune(Go, 'PID', wc, pidtuneOptions('PhaseMargin', pm));
            St = stepinfo(feedback(Ct * Go, 1));
        catch
            continue;
        end
        if isnan(St.SettlingTime) || isnan(St.Overshoot), continue; end
        score = max(0, St.Overshoot - sigma_req) / sigma_req ...
              + max(0, St.SettlingTime - t_p_req) / t_p_req;
        if score < best_score || (score == best_score && St.SettlingTime < best_t)
            best_score = score; best_t = St.SettlingTime;
            Ca = Ct; best_wc = wc; best_pm = pm;
        end
    end
end

W_closed_auto = feedback(Ca * Go, 1);
Sa = stepinfo(W_closed_auto);
err_auto = dcgain(feedback(1, Ca * Go));
[Gm_auto, Pm_auto, ~, Wcp_auto] = margin(Ca * Go);

fprintf('=== 4. Автоматическая настройка с помощью pidtune ===\n');
fprintf('Выбрана пара: wc = %.1f рад/с, PM = %d град\n', best_wc, best_pm);
fprintf('Автонастройка: Kp = %.5f, Ki = %.5f, Kd = %.5f | t_п = %.4f c (<= %.1f: %d), sigma = %.2f %% (<= %d: %d), ошибка = %.4f\n', ...
        Ca.Kp, Ca.Ki, Ca.Kd, Sa.SettlingTime, t_p_req, Sa.SettlingTime <= t_p_req, ...
        Sa.Overshoot, sigma_req, Sa.Overshoot <= sigma_req, err_auto);
fprintf('Запасы устойчивости (З-Н):          Gm = %.2f дБ, Pm = %.2f град (w_c = %.3f)\n', 20*log10(Gm_zn), Pm_zn, Wcp_zn);
fprintf('Запасы устойчивости (Автонастройка): Gm = %.2f дБ, Pm = %.2f град (w_c = %.3f)\n', 20*log10(Gm_auto), Pm_auto, Wcp_auto);
fprintf('Ti = %.4f c, Td = %.4f c (автонастройка)\n', Ca.Kp/Ca.Ki, Ca.Kd/Ca.Kp);

figure('Name', 'Зиглер-Николс vs Автонастройка', 'Color', 'w');
t_cmp2 = 0:0.005:6;
plot(t_cmp2, step(W_closed_zn, t_cmp2), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5); hold on;
plot(t_cmp2, step(W_closed_auto, t_cmp2), 'g-', 'LineWidth', 1.8);
yline(1, 'k:');
grid on;
title('Реакция системы: Зиглер-Николс vs Автонастройка (pidtune)');
xlabel('t, с'); ylabel('h(t)');
legend('Метод Зиглера-Николса', 'Автоматическая настройка (pidtune)', 'Location', 'best');

figure('Name', 'ЛАЧХ и ЛФЧХ', 'Color', 'w');
w_grid = logspace(-2, 3, 1000);
[mag_zn, phase_zn] = bode(C * Go, w_grid);
[mag_auto, phase_auto] = bode(Ca * Go, w_grid);
subplot(2, 1, 1);
semilogx(w_grid, 20*log10(squeeze(mag_zn)), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5); hold on;
semilogx(w_grid, 20*log10(squeeze(mag_auto)), 'g-', 'LineWidth', 1.5);
yline(0, 'k--'); grid on;
title('ЛАЧХ разомкнутой системы'); xlabel('Частота, рад/с'); ylabel('Амплитуда, дБ');
legend('Метод Зиглера-Николса', 'Автонастройка', 'Location', 'best');
subplot(2, 1, 2);
semilogx(w_grid, squeeze(phase_zn), '-', 'Color', [0.9 0.45 0], 'LineWidth', 1.5); hold on;
semilogx(w_grid, squeeze(phase_auto), 'g-', 'LineWidth', 1.5);
yline(-180, 'k--'); grid on;
title('ЛФЧХ разомкнутой системы'); xlabel('Частота, рад/с'); ylabel('Фаза, град');
legend('Метод Зиглера-Николса', 'Автонастройка', 'Location', 'best');
