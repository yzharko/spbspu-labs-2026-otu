clear; 
clc; 
close all;

%% 1. Исследование исходной САУ
% W(s) = 32 / ((0.05*s + 1)*(0.1*s + 1)*(0.2*s + 1))
% Tпп = 0.6 с, M = 1.19, sigma = 20 %
num = 32;
den = [0.001  0.035  0.35  1];
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

% Проверка устойчивости по Гурвицу
char_eq = den + [0 0 0 num];
a0 = char_eq(1);
a1 = char_eq(2);
a3 = char_eq(4);
a2 = char_eq(3);

D1 = a1;
D2 = a1*a2 - a0*a3;
D3 = a3*D2;

fprintf('Определители Гурвица до коррекции:\n');
fprintf('D1=%.5f  D2=%.5f  D3=%.5f\n', D1, D2, D3);

% Исходные запасы устойчивости
[Am, Pm, Wcg, Wcp] = margin(W_open);

figure('Name','Исходная САУ');
subplot(2,1,1);
step(W_closed);
title('Переходная функция исходной замкнутой САУ');
grid on;
subplot(2,1,2);
bode(W_open); grid on; title('ЛАЧХ и ЛФЧХ исходной разомкнутой САУ');

%% 2. Расчёт параметров желаемой ЛАЧХ и ЛФЧХ
M_req = 1.19;
Tpp_req = 0.6;
sigma_req = 20;

% Требуемый запас по фазе из M
gamma_req = asind(1/M_req);

% Эмпирическим путём воздействуем на wc и убеждаемся, 
% что результат попадает в заданные требования
wc = 20;

% Исходная фаза на частоте wc
[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i); 
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

%% 4. Расчёт ПКУ
% W_ku(s) = K * (T1*s + 1) / (T2*s + 1)

% Требуемое фазовое опережение на частоте среза wc
delta_phi = gamma_req - gamma_base;

% Частота максимального фазового опережения ПКУ
wm = 4 * wc;
phi_max = atand(0.5 * (wm/wc + wc/wm) * tand(delta_phi));

% alpha = T1/T2, wm = 1/sqrt(T1*T2)
alpha = (1 + sind(phi_max)) / (1 - sind(phi_max));
T2 = 1 / (wm * sqrt(alpha));
T1 = alpha * T2;

% Определяем K из условия L_желаемое(w) = 0
L_wc = 20*log10(mag_i);
% Амплитудный вклад звена (T1 s+1)/(T2 s+1) на wc
L_zv_wc = 20*log10(sqrt(1+(T1*wc)^2) / sqrt(1+(T2*wc)^2));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

% Геометрическое вычитание асимптотических ЛАЧХ
w = logspace(-1, 4, 1000);

% Асимптотическая ЛАЧХ исходной системы
L_open = 20*log10(num) ...
       - 20*log10(max(1, 0.05*w)) ...
       - 20*log10(max(1, 0.1*w)) ...
       - 20*log10(max(1, 0.2*w));

% Асимптотическая ЛАЧХ желаемой системы
L_des = L_open + L_K ...
      + 20*log10(max(1, T1*w)) ...
      - 20*log10(max(1, T2*w));

% Асимптотическая ЛАЧХ ПКУ
L_ku = L_des - L_open;

% Построение характеристик
figure('Name','Геометрическое вычитание ЛАЧХ');
semilogx(w, L_open, w, L_des, w, L_ku);
grid on;
xlabel('Частота, рад/с');
ylabel('Амплитуда, дБ');
legend('Исходная САУ', 'Желаемая САУ', 'ПКУ', 'Location','best');
title('Геометрическое вычитание асимптотических ЛАЧХ');

% Передаточная функция КУ
W_ku = K * tf([T1 1], [T2 1]);
fprintf('W_ku(s) = %.6f * (%.6f*s + 1)/(%.6f*s + 1)\n', K, T1, T2);

%% 5.1. Скорректированная САУ
W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

% Проверка устойчивости скорректированной САУ по Гурвицу
[~, char_eq2] = tfdata(W_closed_final, 'v');

b0 = char_eq2(1);
b1 = char_eq2(2);
b2 = char_eq2(3);
b3 = char_eq2(4);
b4 = char_eq2(5);

D1_f = b1;
D2_f = b1*b2 - b0*b3;
D3_f = b1*b2*b3 - b0*b3^2 - b1^2*b4;
D4_f = b4*D3_f;

fprintf('Определители Гурвица после коррекции:\n');
fprintf('D1=%.6g  D2=%.6g  D3=%.6g  D4=%.6g\n', D1_f, D2_f, D3_f, D4_f);

% Запасы устойчивости скорректированной системы
[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);

M_fact = norm(W_closed_final, inf);
fprintf('Фактическое M = %.2f (требуется <= %.2f)\n', M_fact, M_req);

%% 5.2. Показатели качества переходного процесса
info = stepinfo(W_closed_final);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

% Локальная функция для форматирования булевых значений
yesNo = @(b) subsref({'НЕТ','ДА'}, struct('type','{}','subs',{{b+1}}));

fprintf('Соответствие: Tпп %.3f <= %.1f ? %s    sigma %.1f <= %.0f ? %s\n', ...
    Tpp_fact, Tpp_req, yesNo(Tpp_fact<=Tpp_req), sigma_fact, sigma_req, yesNo(sigma_fact<=sigma_req));

figure('Name','Частотные характеристики замкнутой САУ');
bode(W_closed_final);
grid on;
title('ЛАЧХ и ЛФЧХ скорректированной замкнутой САУ');

% Переходные характеристики до и после
figure('Name','Переходные характеристики');
step(W_closed, W_closed_final); grid on;
legend('Исходная САУ','Скорректированная САУ','Location','best');
title('Переходные характеристики замкнутых САУ');

%% 3. Сравнение исходных и желаемых ЛАЧХ и ЛФЧХ
figure('Name','ЛАЧХ и ЛФЧХ разомкнутых систем');
bode(W_open, W_ku, W_final);
grid on;
legend('Исходная САУ', 'ПКУ', 'Скорректированная САУ', 'Location', 'best');
title('Сравнение частотных характеристик разомкнутых систем');
