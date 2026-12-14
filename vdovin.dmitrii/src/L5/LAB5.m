clear;
clc;
close all;

num = 100;
T0 = 0.5;
den = [T0 1 0];
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

Tpp_req = 0.2;
M_req = 1.2;
sigma_req = 20;

info0 = stepinfo(W_closed, 'SettlingTimeThreshold', 0.02);
[M0, wr0] = getPeakGain(W_closed);
[~, Pm, ~, Wcp] = margin(W_open);

fprintf('ИСХОДНАЯ САУ\n');
disp('Полюса замкнутой системы:');
disp(pole(W_closed));
if isstable(W_closed)
    disp('Исходная САУ устойчива.');
else
    disp('Исходная САУ неустойчива.');
end
fprintf('Tпп = %.4f с, sigma = %.4f %%, M = %.4f\n', ...
    info0.SettlingTime, info0.Overshoot, M0);
fprintf('Частота резонанса = %.4f рад/с\n', wr0);
fprintf('Запас по фазе = %.4f град., wc = %.4f рад/с\n\n', Pm, Wcp);

figure('NumberTitle', 'off', 'Name', 'Исходная САУ');
t_long = (0:0.001:5)';
[y0, t_long] = step(W_closed, t_long);
plot(t_long, y0, 'b', 'LineWidth', 1.4); grid on;
title('Переходная характеристика исходной САУ');
xlabel('t, с'); ylabel('h(t)');

gamma_req = asind(1/M_req);
wc = 60;
gamma_target = 65;

[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i);
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;
delta_phi = gamma_target - gamma_base;
assert(delta_phi > 0 && delta_phi < 90, 'Неверное фазовое опережение');
alpha = (1+sind(delta_phi))/(1-sind(delta_phi));

w0 = 1/T0;
wz = wc/sqrt(alpha);
wp = wc*sqrt(alpha);

L_wc = 20*log10(mag_i);
L_zv_wc = 10*log10(alpha);
L_K = -L_wc - L_zv_wc;

fprintf('РАСЧЁТ ЖЕЛАЕМОЙ ХАРАКТЕРИСТИКИ\n');
fprintf('Минимальная оценка запаса по фазе = %.4f град.\n', gamma_req);
fprintf('Выбранный запас = %.4f град., wc = %.4f рад/с\n', gamma_target, wc);
fprintf('Исходная фаза на wc = %.4f град.\n', ph_i);
fprintf('delta_phi = %.4f град., alpha = %.6f\n', delta_phi, alpha);
fprintf('w0 = %.6f, wz = %.6f, wp = %.6f рад/с\n', w0, wz, wp);
fprintf('Lисх(wc) = %.4f дБ, Lзв(wc) = %.4f дБ\n', L_wc, L_zv_wc);
fprintf('L_K = %.4f дБ\n\n', L_K);

w = logspace(-1, 4, 3000);
[mag0, ph0] = bode(W_open, w);
L0 = 20*log10(reshape(mag0, 1, []));
ph0 = reshape(ph0, 1, []);
L_des = L0 + L_K ...
    + 10*log10(1+(w/wz).^2) - 10*log10(1+(w/wp).^2);
ph_des = ph0 + atand(w/wz) - atand(w/wp);

figure('NumberTitle', 'off', 'Name', 'Исходные и желаемые ЛАЧХ и ЛФЧХ');
subplot(2,1,1);
semilogx(w, L0, 'b', w, L_des, 'r', 'LineWidth', 1.4); grid on; hold on;
yline(0, 'k:'); xline(wc, 'k:');
xlabel('\omega, рад/с'); ylabel('L, дБ');
title('Исходная и желаемая ЛАЧХ');
legend('Исходная', 'Желаемая', 'Location', 'best');
subplot(2,1,2);
semilogx(w, ph0, 'b', w, ph_des, 'r', 'LineWidth', 1.4); grid on;
xlabel('\omega, рад/с'); ylabel('\phi, град.');
title('Исходная и желаемая ЛФЧХ');
legend('Исходная', 'Желаемая', 'Location', 'best');

L0_as = 20*log10(num) - 20*log10(w) - 20*log10(max(1,w/w0));
L_des_as = L0_as + L_K ...
    + 20*log10(max(1,w/wz)) - 20*log10(max(1,w/wp));
L_ku_as = L_des_as - L0_as;

K = 10^(L_ku_as(1)/20);
T1 = 1/wz;
T2 = 1/wp;
W_ku = K*tf([T1 1], [T2 1]);

fprintf('КОРРЕКТИРУЮЩЕЕ УСТРОЙСТВО\n');
fprintf('K = %.8f, T1 = %.8f с, T2 = %.8f с\n', K, T1, T2);
W_ku

[mag_ku, ph_ku] = bode(W_ku, w);
L_ku = 20*log10(reshape(mag_ku, 1, []));
ph_ku = reshape(ph_ku, 1, []);
figure('NumberTitle', 'off', 'Name', 'Геометрическое вычитание');
subplot(2,1,1);
semilogx(w, L0_as, 'b', w, L_des_as, 'r', 'LineWidth', 1.4); grid on;
title('Исходная и желаемая асимптотические ЛАЧХ');
xlabel('\omega, рад/с'); ylabel('L, дБ');
legend('Исходная', 'Желаемая', 'Location', 'best');
subplot(2,1,2);
semilogx(w, L_ku_as, 'r', w, L_ku, 'k--', 'LineWidth', 1.4); grid on; hold on;
xline(wz, 'k:'); xline(wp, 'k:');
title('ЛАЧХ ПКУ: L_{ку} = L_{ж} - L_{исх}');
xlabel('\omega, рад/с'); ylabel('L, дБ');
legend('Асимптотическая', 'Точная', 'Location', 'best');

W_final = W_ku*W_open;
W_closed_final = feedback(W_final, 1);
[~, Pm2, ~, Wcp2] = margin(W_final);
[M_fact, wr2] = getPeakGain(W_closed_final);
info = stepinfo(W_closed_final, 'SettlingTimeThreshold', 0.02);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

fprintf('\nСКОРРЕКТИРОВАННАЯ САУ\n');
W_final
W_closed_final
disp('Полюса замкнутой скорректированной системы:');
disp(pole(W_closed_final));
if isstable(W_closed_final)
    disp('Скорректированная САУ устойчива.');
else
    disp('Скорректированная САУ неустойчива.');
end
fprintf('Запас по фазе = %.4f град., wc = %.4f рад/с\n', Pm2, Wcp2);
fprintf('Фактическое M = %.4f, частота резонанса = %.4f рад/с\n', M_fact, wr2);

fprintf('\n%-15s %12s %12s %12s\n', 'Показатель', 'До', 'После', 'Требование');
fprintf('%-15s %12.4f %12.4f %12.4f\n', 'Tпп, с', ...
    info0.SettlingTime, Tpp_fact, Tpp_req);
fprintf('%-15s %12.4f %12.4f %12.4f\n', 'M', ...
    M0, M_fact, M_req);
fprintf('%-15s %12.4f %12.4f %12.4f\n', 'sigma, %', ...
    info0.Overshoot, sigma_fact, sigma_req);

[mag_final, ph_final] = bode(W_final, w);
L_final = 20*log10(reshape(mag_final, 1, []));
ph_final = reshape(ph_final, 1, []);

figure('NumberTitle', 'off', 'Name', 'ЛАЧХ и ЛФЧХ разомкнутых САУ и ПКУ');
subplot(2,1,1);
semilogx(w, L0, 'b', w, L_ku, 'k--', w, L_final, 'r', ...
    'LineWidth', 1.4); grid on;
title('ЛАЧХ разомкнутых САУ и ПКУ');
xlabel('\omega, рад/с'); ylabel('L, дБ');
legend('Исходная W', 'ПКУ W_{ку}', 'Скорректированная W', 'Location', 'best');
subplot(2,1,2);
semilogx(w, ph0, 'b', w, ph_ku, 'k--', w, ph_final, 'r', ...
    'LineWidth', 1.4); grid on;
title('ЛФЧХ разомкнутых САУ и ПКУ');
xlabel('\omega, рад/с'); ylabel('\phi, град.');
legend('Исходная W', 'ПКУ W_{ку}', 'Скорректированная W', 'Location', 'best');

[mag_cl0, ph_cl0] = bode(W_closed, w);
[mag_cl1, ph_cl1] = bode(W_closed_final, w);
L_cl0 = 20*log10(reshape(mag_cl0, 1, []));
L_cl1 = 20*log10(reshape(mag_cl1, 1, []));
ph_cl0 = reshape(ph_cl0, 1, []);
ph_cl1 = reshape(ph_cl1, 1, []);

figure('NumberTitle', 'off', 'Name', 'ЛАЧХ и ЛФЧХ замкнутых САУ');
subplot(2,1,1);
semilogx(w, L_cl0, 'b', w, L_cl1, 'r', 'LineWidth', 1.4); grid on;
title('ЛАЧХ замкнутых САУ');
xlabel('\omega, рад/с'); ylabel('L, дБ');
legend('Исходная САУ', 'Скорректированная САУ', 'Location', 'best');
subplot(2,1,2);
semilogx(w, ph_cl0, 'b', w, ph_cl1, 'r', 'LineWidth', 1.4); grid on;
title('ЛФЧХ замкнутых САУ');
xlabel('\omega, рад/с'); ylabel('\phi, град.');
legend('Исходная САУ', 'Скорректированная САУ', 'Location', 'best');

figure('NumberTitle', 'off', 'Name', 'Переходные характеристики');
subplot(2,1,1);
[y_final, ~] = step(W_closed_final, t_long);
plot(t_long, y0, 'b', t_long, y_final, 'r', 'LineWidth', 1.4); grid on;
legend('Исходная САУ', 'Скорректированная САУ', 'Location', 'best');
title('Сравнение переходных характеристик');
xlabel('t, с'); ylabel('h(t)');
subplot(2,1,2);
t = 0:0.0001:0.5;
[y, t] = step(W_closed_final, t);
plot(t, y, 'r', 'LineWidth', 1.4); grid on; hold on;
yline(1, 'k-'); yline(0.98, 'k--'); yline(1.02, 'k--');
xline(Tpp_fact, 'b--'); xline(Tpp_req, 'm:');
title('Скорректированная САУ: зона установления ±2%');
xlabel('t, с'); ylabel('h(t)');
legend('Переходная характеристика', 'Установившееся значение', ...
    'Нижняя граница', 'Верхняя граница', 'Фактическое Tпп', 'Требуемое Tпп', ...
    'Location', 'best');
