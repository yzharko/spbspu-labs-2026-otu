clear;
clc;
close all;

%% 1. Исследование исходной САУ
% W(s) = 50 / (s*(0.2*s+1)*(0.1*s+1)*(0.04*s+1))
num = 50;
den = [0.0008  0.032  0.34  1  0];
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

% Характеристический полином: a4*s^4 + a3*s^3 + a2*s^2 + a1*s + a0.
char_eq = den + [0 0 0 0 num];
a4 = char_eq(1);
a3 = char_eq(2);
a2 = char_eq(3);
a1 = char_eq(4);
a0 = char_eq(5);

D3 = a3*a2*a1 - a3^2*a0 - a4*a1^2;
fprintf('Минор Гурвица D3 = %.5f\n', D3);
[~, ~, ~, Wcp] = margin(W_open);
fprintf('Исходная частота среза: %.3f рад/с\n', Wcp);
fprintf('Устойчива до коррекции (1 = да): %d\n', isstable(W_closed));

t = 0:0.001:1;
figure('Name','Исходная САУ');
step(W_closed, t);
title('Переходная характеристика исходной замкнутой САУ');
grid on;

%% 2. Расчёт параметров желаемой ЛАЧХ
M_req = 1.2;
Tpp_req = 0.5;
sigma_req = 20;

wc = 8;
w_zero = [5 10];
w_pole = [100 100];
T1 = 1 ./ w_zero;
T2 = 1 ./ w_pole;
[mag_i, ~] = bode(W_open, wc);
mag_i = squeeze(mag_i);

%% 3. Расчёт ПКУ
L_wc = 20*log10(mag_i);
L_zv_wc = sum(20*log10(sqrt(1+(T1*wc).^2) ./ sqrt(1+(T2*wc).^2)));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);
W_ku = K * tf([T1(1) 1], [T2(1) 1]) * tf([T1(2) 1], [T2(2) 1]);
fprintf('K=%.8f; нули: %.0f и %.0f рад/с; полюсы: %.0f и %.0f рад/с\n', ...
    K, w_zero(1), w_zero(2), w_pole(1), w_pole(2));

%% 4. Скорректированная САУ
W_desired = tf(num*K, conv(conv([1 0], [0.04 1]), conv([0.01 1], [0.01 1])));
W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);
[~, ~, ~, Wcp2] = margin(W_final);
fprintf('Частота среза после коррекции: %.3f рад/с\n', Wcp2);

%% 5. Показатели качества переходного процесса
info = stepinfo(W_closed_final, 'SettlingTimeThreshold', 0.02);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;
M_fact = getPeakGain(W_closed_final, 1e-6);  % Максимум АЧХ замкнутой САУ
fprintf('Устойчива (1 = да): %d\n', isstable(W_closed_final));
fprintf('Tпп = %.3f с (до %.2f с), sigma = %.2f %% (до %.0f %%), M = %.5f (до %.2f)\n', ...
    Tpp_fact, Tpp_req, sigma_fact, sigma_req, M_fact, M_req);

%% 6. ЛАЧХ/ЛФЧХ исходной и скорректированной САУ
w = logspace(-1, 3, 1000);
figure('Name','Исходные и желаемые частотные характеристики');
bode(W_open, W_desired, w);
grid on;
legend('Исходная разомкнутая САУ','Желаемая разомкнутая САУ','Location','best');
title('ЛАЧХ и ЛФЧХ до коррекции и желаемые характеристики');

L_base = 20*log10(num./w);
L_initial = L_base - 20*log10(max(1,w/5)) - 20*log10(max(1,w/10)) ...
    - 20*log10(max(1,w/25));
L_desired = L_base + L_K - 20*log10(max(1,w/25)) - 40*log10(max(1,w/100));
L_ku = L_desired - L_initial;
figure('Name','Геометрическое вычитание ЛАЧХ');
semilogx(w, L_initial, w, L_desired, w, L_ku, 'LineWidth', 1.3);
grid on;
xlabel('Частота, рад/с');
ylabel('Амплитуда, дБ');
legend('Исходная','Желаемая','ПКУ: желаемая минус исходная','Location','best');
title('Асимптотические ЛАЧХ');

figure('Name','Частотные характеристики скорректированной замкнутой САУ');
bode(W_closed_final, w);
grid on;
title('ЛАЧХ и ЛФЧХ скорректированной замкнутой САУ');

figure('Name','Переходные характеристики');
subplot(2,1,1);
step(W_closed, t);
grid on;
title('Исходная замкнутая САУ');
subplot(2,1,2);
step(W_closed_final, t);
grid on;
title('Скорректированная замкнутая САУ');
