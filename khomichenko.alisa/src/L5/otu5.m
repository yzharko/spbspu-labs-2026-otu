clear;
clc;
close all;

%% 1. Исследование исходной САУ
num = 900;
den = [0.0016 0.1 1 0];

W_open = tf(num, den);
W_closed = feedback(W_open, 1)

% Проверка устойчивости по Гурвицу
D2 = den(2)*den(3) - den(1)*num;
fprintf('Δ2 = %.2f\n', D2);

fprintf('Определитель Гурвица 2-го порядка: D2=%.2f\n', D2);

% Исходные запасы устойчивости
[Am, Pm, Wcg, Wcp] = margin(W_open);

figure('Name','Исходная САУ');
subplot(2,1,1);
step(W_closed);
title('Переходная функция исходной САУ');
grid on;
subplot(2,1,2);
bode(W_open); grid on; title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

%% 2. Расчёт параметров желаемой ЛАЧХ
M_req = 1.5;
sigma_req = 37;

% Требуемый запас по фазе из M
gamma_req = asind(1/M_req)

% Эмпирическим путём воздействуем на wc и убеждаемся,
% что результат попадает в заданные требования
wc = 48;

% Исходная фаза на частоте wc
[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i);
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

%% 3. Рассчёт ПКУ
% W_ku(s) = K * (T1*s + 1) / (T2*s + 1)

% Требуемое добавочное фазовое опережение
delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));

% w_m = 1/sqrt(T1*T2) = wc   =>   T1*T2 = 1/wc^2,  T1 = alpha*T2
T2 = 1 / (wc * sqrt(alpha));
T1 = alpha * T2;

% Определяем K из условия L_желаемое(w) = 0
L_wc = 20*log10(mag_i);
% Амплитудный вклад звена (T1 s+1)/(T2 s+1) на wc
L_zv_wc = 20*log10(sqrt(1+(T1*wc)^2) / sqrt(1+(T2*wc)^2));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

% Передаточная функция КУ
W_ku = K * tf([T1 1], [T2 1])

%% 4. Скорректированная САУ
W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);

M_fact = getPeakGain(W_closed_final);
fprintf('Фактическое M = %.2f (требуется <= %.2f)\n', M_fact, M_req);

info = stepinfo(W_closed_final, 'SettlingTimeThreshold', 0.02);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

fprintf('Запас по фазе = %.2f град.\n', Pm2);
fprintf('Перерегулирование = %.2f %% (допустимо <= %.0f %%)\n', ...
    sigma_fact, sigma_req);
fprintf('Время регулирования по полосе ±2 %% = %.3f с\n', Tpp_fact);

%% 6. ЛАЧХ/ЛФЧХ исходной и скорректированной САУ
figure('Name', 'ЛАЧХ и ЛФЧХ систем');
bode(W_open, W_ku, W_final, W_closed_final);
grid on;
legend('Исходная разомкнутая', 'ПКУ', ...
    'Скорректированная разомкнутая', 'Скорректированная замкнутая', ...
    'Location', 'best');

% Переходные характеристики до и после
figure('Name','Переходные характеристики');
step(W_closed, W_closed_final); grid on;
legend('Исходная САУ','Скорректированная САУ','Location','best');
title('Переходные характеристики замкнутых САУ');

