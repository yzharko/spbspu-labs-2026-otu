clear; clc; close all;

% W(s) = 100 / (s^2 * (0.04s + 1)(0.01s + 1)(0.002s + 1))
% W(s) = 100 / (0.0000008*s^5 + 0.0005*s^4 + 0.052*s^3 + s^2 + 0*s)
% Требования: Tпп <= 0.45 с,  M <= 1.4,  sigma <= 30 %
Tpp_req = 0.45;
M_req = 1.4;
sigma_req = 30;

yn = @(b) subsref({'НЕТ','ДА'}, struct('type','{}','subs',{{b+1}}));

%% Исследование исходной САУ
num = 100;
den = [0.0000008  0.0005  0.052  1  0  0];
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

% Проверка устойчивости по Гурвицу
char_eq = den + [zeros(1, numel(den)-1) num];
fprintf('Характеристический полином замкнутой САУ:\n'); disp(char_eq);
fprintf('Корни:\n'); disp(roots(char_eq));

a0 = char_eq(1);
a1 = char_eq(2);
a2 = char_eq(3);
a3 = char_eq(4);
a4 = char_eq(5);
a5 = char_eq(6);

D1 = a1;
D2 = a1*a2 - a0*a3;
D3 = a1*a2*a3 - a1^2*a4 - a0*a3^2 + a0*a1*a5;
D4 = a4*D3 - a5*(a1*a2^2 - a0*a1*a4 - a0*a2*a3 + a0^2*a5);
D5 = a5 * D4;

fprintf('Определители Гурвица: D1=%.4g  D2=%.4g  D3=%.4g  D4=%.4g  D5=%.4g\n', D1, D2, D3, D4, D5);
fprintf('Исходная система устойчива: %s\n', yn(all([D1 D2 D3 D4 D5] > 0)) );

% Исходные запасы устойчивости
[Gm, Pm, Wcg, Wcp] = margin(W_open);
fprintf('Запас по амплитуде Gm = %.2f дБ (при w = %.2f рад/с)\n', 20*log10(Gm), Wcg);
fprintf('Запас по фазе Pm = %.2f град (при w_c = %.2f рад/с)\n', Pm, Wcp);

figure('Name','Исходная САУ');
subplot(2,1,1);
step(W_closed);
title('Переходная функция исходной САУ');
grid on;
subplot(2,1,2);
bode(W_open); grid on; title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

%% Расчет параметров желаемой ЛАЧХ и ПКУ

% Требуемый запас по фазе
gamma_req = asind(1/M_req);
fprintf('\nТребуемый запас по фазе gamma_req = %.2f град\n', gamma_req);

% Выбор новой частоты среза wc эмпирическим путем
wc_target = 16;

% Текущая фаза исходной системы на выбранной частоте
[mag_i, ph_i] = bode(W_open, wc_target);
mag_i = squeeze(mag_i);
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

fprintf('Выбрана частота среза wc = %.1f рад/с\n', wc_target);
fprintf('Текущий запас по фазе на wc: %.2f град\n', gamma_base);

% Требуемое добавочное фазовое опережение
delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));
fprintf('Необходимое опережение: %.1f град (alpha = %.2f)\n', delta_phi, alpha);

% Расчет постоянных времени ПКУ
T2 = 1 / (wc_target * sqrt(alpha));
T1 = alpha * T2;

% Расчет коэффициента усиления ПКУ
% Условие: |W_ku(jwc) * W_open(jwc)| = 1  =>  L(wc) = 0 дБ
L_wc    = 20*log10(mag_i);
L_zv_wc = 10*log10(alpha);
K_ku    = 10^((0 - L_wc - L_zv_wc)/20);

W_ku = K_ku * tf([T1 1], [T2 1]);

fprintf('\nПараметры ПКУ:\n');
fprintf('  K  = %.4f\n', K_ku);
fprintf('  T1 = %.4f с\n', T1);
fprintf('  T2 = %.6f с\n', T2);
fprintf('  W_ku(s) = %.4f * (%.4fs + 1) / (%.6fs + 1)\n', K_ku, T1, T2);
fprintf('  Сопрягающие частоты ПКУ: 1/T1 = %.3f рад/с, 1/T2 = %.1f рад/с\n', 1/T1, 1/T2);

W_open_final   = W_ku * W_open;
W_closed_final = feedback(W_open_final, 1);

%% ЛАЧХ, ЛФЧХ и геометрическое вычитание
function L = asym_lach(w, K, nu, zer, pol)
L = 20*log10(K) - 20*nu*log10(w);
for a = zer, L = L + 20*log10(max(w/a, 1)); end
for a = pol, L = L - 20*log10(max(w/a, 1)); end
end

w = logspace(-2, 4, 3000);
L_isx  = asym_lach(w, 100,        2, [],     [25 100 500]);
L_zhel = asym_lach(w, 100*K_ku,   2, [1/T1], [25 100 500 1/T2]);
L_ku   = L_zhel - L_isx;

[m0, p0] = bode(W_open,       w);
[m1, p1] = bode(W_open_final, w);
[mk, pk] = bode(W_ku,         w);
p0 = squeeze(p0);  p1 = squeeze(p1);  pk = squeeze(pk);

figure('Name', 'ЛАЧХ/ЛФЧХ: исходная, желаемая, ПКУ');

ax1 = subplot(2,1,1);
semilogx(w, L_isx, w, L_zhel, w, L_ku, w, zeros(size(w)), 'k:');
grid on; ylabel('Magnitude (dB)');
legend('Исходная', 'Желаемая', 'ПКУ  (L_{ку} = L_{жел} - L_{исх})', 'Location', 'southwest');
title('ЛАЧХ: исходная, желаемая и корректирующее устройство');

ax2 = subplot(2,1,2);
semilogx(w, p0, w, p1, w, pk, w, -180*ones(size(w)), 'k:');
grid on; ylabel('Phase (deg)'); xlabel('Frequency (rad/s)');
legend('Исходная', 'Желаемая', 'ПКУ', 'Location', 'southwest');
title('ЛФЧХ: исходная, желаемая и корректирующее устройство');

linkaxes([ax1 ax2], 'x');  xlim([w(1) w(end)]);

%% Скорректированная замкнутая САУ
[Gm2, Pm2, Wcg2, Wcp2] = margin(W_open_final);
info5  = stepinfo(W_closed_final, 'SettlingTimeThreshold', 0.05);
info2  = stepinfo(W_closed_final, 'SettlingTimeThreshold', 0.02);
M_fact = norm(W_closed_final, Inf);

% Проверка устойчивости
[n_f, d_f] = tfdata(W_open_final, 'v');
char_f = d_f + [zeros(1, numel(d_f)-numel(n_f)) n_f];
fprintf('\nХарактеристический полином скорректированной САУ:\n'); disp(char_f);
fprintf('Корни:\n'); disp(roots(char_f));

fprintf('\nСкорректированная система:\n');
fprintf('  Устойчива: %s\n', yn(isstable(W_closed_final)));
fprintf('  wср = %.2f рад/с, Pm = %.1f град (треб. >= %.1f), Gm = %.1f дБ\n', ...
    Wcp2, Pm2, gamma_req, 20*log10(Gm2));
fprintf('  Tпп(5%%) = %.3f с, Tпп(2%%) = %.3f с (треб. <= %.2f): %s\n', ...
    info5.SettlingTime, info2.SettlingTime, Tpp_req, ...
    yn(info5.SettlingTime <= Tpp_req && info2.SettlingTime <= Tpp_req));
fprintf('  sigma = %.1f %% (треб. <= %g): %s\n', info5.Overshoot, sigma_req, yn(info5.Overshoot <= sigma_req));
fprintf('  M = %.3f (треб. <= %.2f): %s\n', M_fact, M_req, yn(M_fact <= M_req));

figure('Name', 'Переходная характеристика скорректированной САУ');
step(W_closed_final, 1); grid on;
title('Скорректированная САУ');

figure('Name', 'ЛАЧХ/ЛФЧХ скорректированной замкнутой САУ');
bode(W_closed_final); grid on;
title('ЛАЧХ и ЛФЧХ скорректированной замкнутой системы');

%% 6. Сводка до/после коррекции
fprintf('\n%-24s %-16s %-16s %s\n', 'Показатель', 'До коррекции', 'После', 'Требуется');
fprintf('%-24s %-16s %-16s\n',     'Устойчивость', 'неустойчива', yn(isstable(W_closed_final)));
fprintf('%-24s %-16.2f %-16.2f\n', 'wср, рад/с', Wcp, Wcp2);
fprintf('%-24s %-16.1f %-16.1f >= %.1f\n', 'Запас по фазе, град', Pm, Pm2, gamma_req);
fprintf('%-24s %-16s %-16.3f <= %.2f\n',   'Tпп (5%), с', '-', info5.SettlingTime, Tpp_req);
fprintf('%-24s %-16s %-16.1f <= %g\n',     'sigma, %', '-', info5.Overshoot, sigma_req);
fprintf('%-24s %-16s %-16.3f <= %.2f\n',   'M', '-', M_fact, M_req);
