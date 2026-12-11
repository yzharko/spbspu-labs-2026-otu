clear; clc; close all;

num = 200;
den = [0.00002  0.0032  0.13  1  0];
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

% Проверка устойчивости по Гурвицу
char_eq = den + [0 0 0 0 num];
a0 = char_eq(1);
a1 = char_eq(2);
a2 = char_eq(3);
a3 = char_eq(4);
a4 = char_eq(5);

D1 = a1;
D2 = a1*a2 - a0*a3;
D3 = a1*a2*a3 - a1^2*a4 - a0*a3^2;
D4 = a4 * D3;

fprintf('Определители Гурвица: D1=%.4f  D2=%.4f  D3=%.4f  D4=%.4f\n', ...
    D1, D2, D3, D4);

poles_cl = pole(W_closed);
disp('Полюса исходной замкнутой системы:');
disp(poles_cl);

% Исходные запасы устойчивости
[Am, Pm, Wcg, Wcp] = margin(W_open);

figure('Name','Исходная САУ');
subplot(2,1,1);
step(W_closed); 
title('Переходная функция исходной САУ');
grid on;
subplot(2,1,2);
bode(W_open); grid on; 
title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

% 2. Расчёт параметров желаемой ЛАЧХ
M_req = 1.35;
Tpp_req = 0.8;
sigma_req = 30;

% Требуемый запас по фазе из M
gamma_req = asind(1/M_req);

% Желаемая частота среза (подбирается эмпирически)
wc = 10;

% Исходная фаза на частоте wc
[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i); 
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

fprintf('\ngamma_req = %.2f град\n', gamma_req);
fprintf('phi_исх(wc) = %.2f град\n', ph_i);
fprintf('gamma_base = %.2f град\n', gamma_base);

% 3. Расчёт ПКУ
% Требуемое добавочное фазовое опережение
delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));

% w_m = 1/sqrt(T1*T2) = wc   =>   T1*T2 = 1/wc^2,  T1 = alpha*T2
T2 = 1 / (wc * sqrt(alpha));
T1 = alpha * T2;

% Определяем K из условия L_желаемое(w) = 0
L_wc = 20*log10(mag_i);
% Амплитудный вклад звена (T1 s+1)/(T2 s+1) на wc
L_zv_wc = 10*log10(alpha);
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

fprintf('\ndelta_phi = %.2f град\n', delta_phi);
fprintf('alpha = %.4f\n', alpha);
fprintf('T1 = %.4f с, T2 = %.4f с\n', T1, T2);
fprintf('L_исх(wc) = %.2f дБ\n', L_wc);
fprintf('L_зв(wc) = %.2f дБ\n', L_zv_wc);
fprintf('K = %.4f\n', K);

% Передаточная функция КУ
W_ku = K * tf([T1 1], [T2 1]);
disp('W_ku(s) =');
W_ku

% 4. Скорректированная САУ
W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

% Полюса скорректированной замкнутой системы
poles_corr = pole(W_closed_final);
disp('Полюса скорректированной замкнутой системы:');
disp(poles_corr);

% Запасы устойчивости скорректированной системы
[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);

[mag_cl, ~, ~] = bode(W_closed_final);
M_fact = max(squeeze(mag_cl));
fprintf('Фактическое M = max|Phi(jw)| = %.3f (требуется <= %.2f)\n', ...
    M_fact, M_req);

% Показатели качества переходного процесса
info = stepinfo(W_closed_final);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

yesNo = @(b) subsref({'НЕТ','ДА'}, struct('type','{}','subs',{{b+1}}));

fprintf('Соответствие: Tпп %.3f <= %.1f ? %s    sigma %.1f <= %.0f ? %s\n', ...
    Tpp_fact, Tpp_req, yesNo(Tpp_fact<=Tpp_req), ...
    sigma_fact, sigma_req, yesNo(sigma_fact<=sigma_req));

figure('Name','ЛАЧХ/ЛФЧХ систем');
bode(W_open, W_ku, W_final); grid on;
legend('Исходная W_{open}', 'ПКУ W_{ku}', 'Скорректированная W_{corr}', ...
    'Location','best');
title('ЛАЧХ и ЛФЧХ — исходная, ПКУ, скорректированная');

figure('Name','Переходные характеристики');
step(W_closed, W_closed_final); grid on;
legend('Исходная САУ','Скорректированная САУ','Location','best');
title('Переходные характеристики замкнутых САУ');

