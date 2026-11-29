clear;
clc;
close all;

K0 = 363;
s = tf('s');
W_open = K0 / (s*(0.1*s + 1)*(0.02*s + 1));
W_closed = feedback(W_open, 1);

char_eq = [0.002 0.12 1 K0];
a0 = char_eq(1);
a1 = char_eq(2);
a2 = char_eq(3);
a3 = char_eq(4);

D1 = a1;
D2 = a1*a2 - a0*a3;
D3 = a3*D2;
fprintf('Определители Гурвица: D1=%.4f  D2=%.4f  D3=%.4f\n', D1, D2, D3);

disp('Полюса исходной замкнутой системы:');
disp(pole(W_closed));

[Gm, Pm, Wcg, Wcp] = margin(W_open);
fprintf('Исходная САУ: wc = %.2f рад/с, запас по фазе = %.2f град, запас по амплитуде = %.2f дБ на %.2f рад/с\n', ...
    Wcp, Pm, 20*log10(Gm), Wcg);

figure('Name', 'Исходная САУ');
step(W_closed, 0:0.001:0.5);
grid on;
title('Переходная характеристика исходной замкнутой САУ');

M_req = 1.5;
sigma_req = 37;

gamma_req = asind(1/M_req);

fprintf('\nПеребор частоты среза:\n   wc     alpha       M    sigma, %%    Tпп, с\n');
for wc_try = [20 25 30 35 40 45 50 55 60]
    [mag_t, ph_t] = bode(W_open, wc_try);
    delta_t = gamma_req - (180 + squeeze(ph_t));
    alpha_t = (1 + sind(delta_t)) / (1 - sind(delta_t));
    T2_t = 1 / (wc_try * sqrt(alpha_t));
    K_t = 1 / (squeeze(mag_t) * sqrt(alpha_t));
    W_try = feedback(K_t * tf([alpha_t*T2_t 1], [T2_t 1]) * W_open, 1);
    info_t = stepinfo(W_try);
    fprintf('%5.0f %9.2f %7.4f %9.2f %10.4f\n', wc_try, alpha_t, getPeakGain(W_try), ...
        info_t.Overshoot, info_t.SettlingTime);
end

wc = 50;

[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i);
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));

T2 = 1 / (wc * sqrt(alpha));
T1 = alpha * T2;

L_wc = 20*log10(mag_i);
L_zv_wc = 20*log10(sqrt(1+(T1*wc)^2) / sqrt(1+(T2*wc)^2));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

W_ku = K * tf([T1 1], [T2 1]);

fprintf('\nОпережение по фазе: %.2f град, alpha = %.2f\n', delta_phi, alpha);
fprintf('T1 = %.5f с, T2 = %.6f с, K = %.4f\n', T1, T2, K);

w = logspace(0, 3, 2000);
asy = @(T) 20*max(0, log10(T*w));

L_isx = 20*log10(K0 ./ w) - asy(0.1) - asy(0.02);
L_zh  = 20*log10(K*K0 ./ w) - asy(0.1) - asy(0.02) + asy(T1) - asy(T2);
L_ku  = L_zh - L_isx;

figure('Name', 'Асимптотические ЛАЧХ');
semilogx(w, L_isx, 'b', w, L_zh, 'r', w, L_ku, 'g--', 'LineWidth', 1.5);
grid on; yline(0, 'k');
legend('L_{исх}', 'L_{ж}', 'L_{ку}', 'Location', 'southwest');
xlabel('\omega, рад/с'); ylabel('L, дБ');
title('Асимптотические ЛАЧХ: исходная, желаемая, ПКУ');

W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

[Gm2, Pm2, Wcg2, Wcp2] = margin(W_final);
fprintf('\nСкорректированная САУ: wc = %.2f рад/с, запас по фазе = %.2f град, запас по амплитуде = %.2f дБ на %.2f рад/с\n', ...
    Wcp2, Pm2, 20*log10(Gm2), Wcg2);
disp('Полюса скорректированной замкнутой системы:');
disp(pole(W_closed_final));

[M_fact, w_peak] = getPeakGain(W_closed_final);
fprintf('Фактическое M = %.4f на %.2f рад/с (требуется <= %.1f)\n', M_fact, w_peak, M_req);

info = stepinfo(W_closed_final);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

yesNo = @(b) subsref({'НЕТ','ДА'}, struct('type','{}','subs',{{b+1}}));

fprintf('Tпп = %.4f с, sigma = %.2f %%\n', Tpp_fact, sigma_fact);
fprintf('Соответствие: sigma %.1f <= %.0f ? %s    M %.3f <= %.1f ? %s\n', ...
    sigma_fact, sigma_req, yesNo(sigma_fact<=sigma_req), M_fact, M_req, yesNo(M_fact<=M_req));

figure('Name', 'ЛАЧХ/ЛФЧХ разомкнутых систем');
bode(W_open, W_final); grid on;
legend('Исходная', 'Скорректированная', 'Location', 'best');
title('ЛАЧХ и ЛФЧХ исходной и скорректированной систем');

figure('Name', 'Переходная характеристика скорректированной САУ');
step(W_closed_final); grid on;
title('Переходная характеристика скорректированной замкнутой САУ');

figure('Name', 'ЛАЧХ/ЛФЧХ замкнутой скорректированной САУ');
bode(W_closed_final); grid on;
title('ЛАЧХ и ЛФЧХ скорректированной замкнутой САУ');
