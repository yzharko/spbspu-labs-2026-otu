clear;
clc;
close all;

K_0 = 300;
T_a = 0.2;
T_b = 0.01;

M_limit = 1.3;
sigma_limit = 27;

T_hf = 0.002;
omega_grid = logspace(-1, 4, 2000);
t_orig = linspace(0, 0.5, 1000);
t_corr = linspace(0, 0.2, 1000);
line_width = 1.5;

%% Построение исходной системы и оценка её устойчивости
s = tf('s');
W_open_0 = K_0 / (s * (T_a * s + 1) * (T_b * s + 1));
W_closed_0 = feedback(W_open_0, 1);

poles_0 = pole(W_closed_0);
[Gm_0, Pm_0, Wcg_0, Wcp_0] = margin(W_open_0);
is_stable_0 = isstable(W_closed_0);

[y_0, t_0] = step(W_closed_0, t_orig);

figure('Name', 'Переходная характеристика исходной системы', 'Color', 'w');
plot(t_0, y_0, 'LineWidth', line_width, 'DisplayName', 'h_{исх}(t)');
grid on;
xlabel('Время t, с');
ylabel('h_{исх}(t)');
title('Переходная характеристика исходной замкнутой системы');
legend('show', 'Location', 'best');

%% Расчет параметров желаемой системы и ПКУ
gamma_req = asind(1 / M_limit);
tan_beta = tand(90 - gamma_req);

a_q = T_b * T_hf * tan_beta;
b_q = T_b + T_hf;
c_q = -tan_beta;
wc = (-b_q + sqrt(b_q^2 - 4 * a_q * c_q)) / (2 * a_q);

K_des = wc * sqrt(1 + (wc * T_b)^2) * sqrt(1 + (wc * T_hf)^2);
W_open_des = K_des / (s * (T_b * s + 1) * (T_hf * s + 1));

K_ku = K_des / K_0;
W_ku = K_ku * (T_a * s + 1) / (T_hf * s + 1);

W_open_corr = W_open_0 * W_ku;
W_closed_corr = feedback(W_open_corr, 1);

poles_corr = pole(W_closed_corr);
[Gm_corr, Pm_corr, Wcg_corr, Wcp_corr] = margin(W_open_corr);
M_corr = getPeakGain(W_closed_corr);
step_corr = stepinfo(W_closed_corr);

%% Сравнение располагаемой и желаемой ЛАЧХ/ЛФЧХ
[mag_0, ph_0] = bode(W_open_0, omega_grid);
[mag_d, ph_d] = bode(W_open_des, omega_grid);

L_0 = 20 * log10(reshape(squeeze(mag_0), size(omega_grid)));
L_d = 20 * log10(reshape(squeeze(mag_d), size(omega_grid)));
phi_0 = reshape(squeeze(ph_0), size(omega_grid));
phi_d = reshape(squeeze(ph_d), size(omega_grid));

figure('Name', 'Сравнение ЛАЧХ и ЛФЧХ разомкнутых систем', 'Color', 'w');
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
hold on;
grid on;
semilogx(omega_grid, L_0, 'b', 'LineWidth', line_width, 'DisplayName', 'Исходная W_0(s)');
semilogx(omega_grid, L_d, 'r', 'LineWidth', line_width, 'DisplayName', 'Желаемая W_ж(s)');
yline(0, 'k:', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log');
xlabel('Частота \omega, рад/с');
ylabel('L(\omega), дБ');
title('Логарифмическая амплитудно-частотная характеристика');
legend('show', 'Location', 'best');
hold off;

nexttile;
hold on;
grid on;
semilogx(omega_grid, phi_0, 'b', 'LineWidth', line_width, 'DisplayName', 'Исходная W_0(s)');
semilogx(omega_grid, phi_d, 'r', 'LineWidth', line_width, 'DisplayName', 'Желаемая W_ж(s)');
yline(-180, 'k:', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log');
xlabel('Частота \omega, рад/с');
ylabel('\phi(\omega), град');
title('Логарифмическая фазо-частотная характеристика');
legend('show', 'Location', 'best');
hold off;

sgtitle('Сравнение частотных характеристик исходной и желаемой систем');

%% Геометрическое вычитание асимптотических ЛАЧХ
L_0_asy = 20 * log10(K_0 ./ omega_grid) ...
    - 20 * log10(max(1, omega_grid * T_a)) ...
    - 20 * log10(max(1, omega_grid * T_b));

L_des_asy = 20 * log10(K_des ./ omega_grid) ...
    - 20 * log10(max(1, omega_grid * T_b)) ...
    - 20 * log10(max(1, omega_grid * T_hf));

L_ku_asy = L_des_asy - L_0_asy;

figure('Name', 'Асимптотические ЛАЧХ', 'Color', 'w');
hold on;
grid on;
semilogx(omega_grid, L_0_asy, 'b', 'LineWidth', line_width, 'DisplayName', 'L_0(\omega)');
semilogx(omega_grid, L_des_asy, 'r', 'LineWidth', line_width, 'DisplayName', 'L_ж(\omega)');
semilogx(omega_grid, L_ku_asy, 'g--', 'LineWidth', line_width, 'DisplayName', 'L_{ку}(\omega) = L_ж - L_0');
yline(0, 'k:', 'HandleVisibility', 'off');
set(gca, 'XScale', 'log');
xlabel('Частота \omega, рад/с');
ylabel('L(\omega), дБ');
title('Геометрическое вычитание асимптотических ЛАЧХ');
legend('show', 'Location', 'best');
hold off;

%% Проверка скорректированной замкнутой системы
[mag_cl, ph_cl] = bode(W_closed_corr, omega_grid);
L_cl = 20 * log10(reshape(squeeze(mag_cl), size(omega_grid)));
phi_cl = reshape(squeeze(ph_cl), size(omega_grid));

figure('Name', 'Частотные характеристики скорректированной замкнутой системы', 'Color', 'w');
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
semilogx(omega_grid, L_cl, 'LineWidth', line_width);
grid on;
set(gca, 'XScale', 'log');
xlabel('Частота \omega, рад/с');
ylabel('L_{зам}(\omega), дБ');
title('ЛАЧХ замкнутой системы');

nexttile;
semilogx(omega_grid, phi_cl, 'LineWidth', line_width);
grid on;
set(gca, 'XScale', 'log');
xlabel('Частота \omega, рад/с');
ylabel('\phi_{зам}(\omega), град');
title('ЛФЧХ замкнутой системы');

sgtitle('Частотные характеристики скорректированной замкнутой системы');

[y_c, t_c] = step(W_closed_corr, t_corr);

figure('Name', 'Переходная характеристика скорректированной системы', 'Color', 'w');
hold on;
grid on;
plot(t_c, y_c, 'LineWidth', line_width, 'DisplayName', 'h_{скор}(t)');
yline(1.0, 'k--', 'DisplayName', 'Установившееся значение');
yline(1.02, 'k:', 'HandleVisibility', 'off');
yline(0.98, 'k:', 'HandleVisibility', 'off');
xlabel('Время t, с');
ylabel('h_{скор}(t)');
title('Переходная характеристика скорректированной замкнутой системы');
legend('show', 'Location', 'best');
hold off;

%% Вывод числовых показателей
fprintf('Исходная система:\n');
fprintf('  Устойчивость замкнутой системы: %d\n', is_stable_0);
fprintf('  w_ср = %.4f рад/с, w_pi = %.4f рад/с\n', Wcp_0, Wcg_0);
fprintf('  Pm = %.2f град, Gm = %.2f дБ (%.4f абс)\n', Pm_0, 20 * log10(Gm_0), Gm_0);
fprintf('  Полюса замкнутой системы:\n');
for k = 1:numel(poles_0)
    fprintf('    s%d = % .4f %+.4fj\n', k, real(poles_0(k)), imag(poles_0(k)));
end

fprintf('\nЖелаемая система и ПКУ:\n');
fprintf('  gamma_треб = %.2f град, w_c = %.2f рад/с\n', gamma_req, wc);
fprintf('  K_ж = %.4f, T_b = %.4f с, T_вч = %.4f с\n', K_des, T_b, T_hf);
fprintf('  K_ку = %.4f (%.2f дБ), w_z = %.2f рад/с, w_p = %.2f рад/с\n', ...
    K_ku, 20 * log10(K_ku), 1 / T_a, 1 / T_hf);
fprintf('  ВЧ усиление ПКУ: %.2f дБ\n', 20 * log10(K_ku * T_a / T_hf));
fprintf('  W_ку(s) = %.4f * (%.4f*s + 1) / (%.4f*s + 1)\n', K_ku, T_a, T_hf);

fprintf('\nСкорректированная система:\n');
fprintf('  w_ср = %.4f рад/с, w_pi = %.4f рад/с\n', Wcp_corr, Wcg_corr);
fprintf('  Pm = %.2f град, Gm = %.2f дБ\n', Pm_corr, 20 * log10(Gm_corr));
fprintf('  M = %.4f (<= %.2f), перерегулирование = %.2f%%, T_пп = %.4f с\n', ...
    M_corr, M_limit, step_corr.Overshoot, step_corr.SettlingTime);
fprintf('  Полюса замкнутой системы:\n');
for k = 1:numel(poles_corr)
    fprintf('    s%d = % .4f %+.4fj\n', k, real(poles_corr(k)), imag(poles_corr(k)));
end
