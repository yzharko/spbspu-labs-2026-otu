clear;
clc;
close all;

%% 1. Исследование исходной САУ
%  Вариант 2: W(s) = 32 / ((0.05*s + 1)*(0.1*s + 1)*(0.2*s + 1))
%  Tпп = 0.6 с, M = 1.19, sigma = 20 %
num = 32;
den = conv(conv([0.05 1], [0.1 1]), [0.2 1]);
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

% Проверка устойчивости по Гурвицу
% характеристический полином: a3*s^3 + a2*s^2 + a1*s + a0
char_eq = den + [0 0 0 num];
a3 = char_eq(1);
a2 = char_eq(2);
a1 = char_eq(3);
a0 = char_eq(4);

D1 = a2;
D2 = a2*a1 - a3*a0;
D3 = a0 * D2;

fprintf('Определители Гурвица: D1=%.4f  D2=%.4f  D3=%.4f\n', D1, D2, D3);

if D1 > 0 && D2 > 0 && D3 > 0
    fprintf('Исходная САУ устойчива\n');
else
    fprintf('Исходная САУ неустойчива\n');
end

% Исходные запасы устойчивости
[Am, Pm, Wcg, Wcp] = margin(W_open);
fprintf('Исходная САУ: Pm = %.2f град, Am = %.2f, wc = %.2f рад/с\n', Pm, Am, Wcp);

t = 0:0.001:2;

figure('Name','Исходная САУ - переходная функция');
step(W_closed, t);
title('Переходная функция исходной САУ');
grid on;

figure('Name','Исходная САУ - ЛАЧХ/ЛФЧХ');
bode(W_open);
grid on;
title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

%% 2. Расчёт параметров желаемой ЛАЧХ
M_req = 1.19;
Tpp_req = 0.6;
sigma_req = 20;

% Требуемый запас по фазе из M
gamma_req = asind(1/M_req);

% Эмпирическим путём воздействуем на wc и убеждаемся,
% что результат попадает в заданные требования
wc = 12;

% Исходная система статическая и неустойчивая, одним опережающим звеном
% её не исправить. Добавляем ПИ-звено (Ti = 0.2 гасит самую большую
% постоянную времени и делает систему астатической)
Ti = 0.2;
W_pi = tf([Ti 1], [Ti 0]);
W_1 = W_pi * W_open;

% Фаза системы с ПИ-звеном на частоте wc
[mag_i, ph_i] = bode(W_1, wc);
mag_i = squeeze(mag_i);
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

%% 3. Расчёт ПКУ
% W_ku(s) = W_pi(s) * K * (T1*s + 1) / (T2*s + 1)

% Требуемое добавочное фазовое опережение
delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));

% w_m = 1/sqrt(T1*T2) = wc   =>   T1*T2 = 1/wc^2,  T1 = alpha*T2
T2 = 1 / (wc * sqrt(alpha));
T1 = alpha * T2;

% Определяем K из условия L_желаемое(wc) = 0
L_wc = 20*log10(mag_i);
% Амплитудный вклад звена (T1 s+1)/(T2 s+1) на wc
L_zv_wc = 20*log10(sqrt(1+(T1*wc)^2) / sqrt(1+(T2*wc)^2));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

fprintf('\ngamma_req = %.2f, gamma_base = %.2f, delta_phi = %.2f\n', gamma_req, gamma_base, delta_phi);
fprintf('alpha = %.3f, T1 = %.4f, T2 = %.4f, K = %.4f\n', alpha, T1, T2, K);

% Передаточная функция КУ
W_lead = K * tf([T1 1], [T2 1]);
W_ku = W_pi * W_lead;
W_ku

%% 4. Скорректированная САУ
W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

% Запасы устойчивости скорректированной системы
[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);
fprintf('Скорректированная САУ: Pm = %.2f град, wc = %.2f рад/с\n', Pm2, Wcp2);

M_fact = 1 / sind(Pm2);
fprintf('Фактическое M = 1/sin(Pm) = %.2f (требуется <= %.2f)\n', M_fact, M_req);

%% 5. Показатели качества переходного процесса
info = stepinfo(W_closed_final);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

if Tpp_fact <= Tpp_req
    ans_T = 'ДА';
else
    ans_T = 'НЕТ';
end

if sigma_fact <= sigma_req
    ans_s = 'ДА';
else
    ans_s = 'НЕТ';
end

fprintf('Соответствие: Tпп %.3f <= %.1f ? %s    sigma %.1f <= %.0f ? %s\n', ...
    Tpp_fact, Tpp_req, ans_T, sigma_fact, sigma_req, ans_s);

%% 6. ЛАЧХ/ЛФЧХ исходной, желаемой и корректирующего устройства
figure('Name','Исходная и желаемая ЛАЧХ/ЛФЧХ');
bode(W_open, W_final);
grid on;
legend('Исходная W','Желаемая (скорректированная) W_{скор}','Location','best');
title('ЛАЧХ/ЛФЧХ - исходная и желаемая');

figure('Name','ЛАЧХ/ЛФЧХ ПКУ');
bode(W_ku);
grid on;
title('ЛАЧХ/ЛФЧХ корректирующего устройства W_{ku}');

figure('Name','ЛАЧХ/ЛФЧХ систем');
bode(W_open, W_ku, W_final);
grid on;
legend('Исходная W','ПКУ W_{ku}','Скорректированная W_{скор}','Location','best');
title('ЛАЧХ/ЛФЧХ - исходная, ПКУ, скорректированная');

% Переходная характеристика скорректированной системы
figure('Name','Переходная характеристика');
step(W_closed_final, t);
grid on;
title('Переходная характеристика скорректированной САУ');
