clear;
clc;
close all;

% Вариант 6: W(s) = 900 / (s*(0.08*s+1)*(0.02*s+1))
% M = 1.5, sigma = 37

Ta = 0.08;
Tb = 0.02;
num = 900;
den = conv([1 0], conv([Ta 1], [Tb 1]));
W_open = tf(num, den);
W_closed = feedback(W_open, 1);

char_eq = den + [0 0 0 num];
a0 = char_eq(1);
a1 = char_eq(2);
a2 = char_eq(3);
a3 = char_eq(4);

D1 = a1;
D2 = a1*a2 - a0*a3;
D3 = a3 * D2;

fprintf('Определители Гурвица: D1=%.4f  D2=%.4f  D3=%.4f\n', D1, D2, D3);
if D1 > 0 && D2 > 0 && D3 > 0
    fprintf('Исходная замкнутая САУ устойчива\n');
else
    fprintf('Исходная замкнутая САУ неустойчива\n');
end
fprintf('Корни характеристического уравнения:\n');
disp(roots(char_eq));

[Am, Pm, Wcg, Wcp] = margin(W_open);
fprintf('Исходные запасы: Am = %.4f (%.2f дБ), Pm = %.2f град, Wcp = %.2f рад/с\n', ...
  Am, 20*log10(Am), Pm, Wcp);

figure('Name','Исходная САУ: переходная характеристика');
step(W_closed, 0.5);
grid on;
title('Переходная функция исходной замкнутой САУ (неустойчива)');

figure('Name','Исходная САУ: ЛАЧХ/ЛФЧХ');
bode(W_open);
grid on;
title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

M_req = 1.5;
sigma_req = 37;

gamma_req = asind(1/M_req);

wc_grid = 10 : 0.5 : 75;
delta_phi_max = 85;       

best_Tpp = inf;
wc = NaN;

for w_cand = wc_grid
  [mag_c, ph_c] = bode(W_open, w_cand);
  mag_c = squeeze(mag_c);
  ph_c = squeeze(ph_c);

  d_phi = gamma_req - (180 + ph_c);
  if d_phi <= 0 || d_phi >= delta_phi_max
    continue;
  end

  alp = (1 + sind(d_phi)) / (1 - sind(d_phi));
  t2 = 1 / (w_cand * sqrt(alp));
  t1 = alp * t2;

  l_wc = 20*log10(mag_c);
  l_zv = 20*log10(sqrt(1 + (t1*w_cand)^2) / sqrt(1 + (t2*w_cand)^2));
  k_c = 10^((-l_wc - l_zv) / 20);

  W_cl_c = feedback(k_c * tf([t1 1], [t2 1]) * W_open, 1);
  if ~isstable(W_cl_c)
    continue;
  end

  M_c = getPeakGain(W_cl_c);       
  st = stepinfo(W_cl_c);

  if M_c <= M_req && st.Overshoot <= sigma_req && st.SettlingTime < best_Tpp
    best_Tpp = st.SettlingTime;
    wc = w_cand;
  end
end

if isnan(wc)
  error('Не удалось подобрать wc');
end

[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i);
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));

T2 = 1 / (wc * sqrt(alpha));
T1 = alpha * T2;

L_wc = 20*log10(mag_i);
L_zv_wc = 20*log10(sqrt(1 + (T1*wc)^2) / sqrt(1 + (T2*wc)^2));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

W_ku = K * tf([T1 1], [T2 1]);

fprintf('Параметры желаемой системы и ПКУ');
fprintf('Требуемый запас по фазе gamma_req = %.2f град\n', gamma_req);
fprintf('Выбранная частота среза wc = %.2f рад/с\n', wc);
fprintf('Исходный запас по фазе на wc = %.2f град, добавочное опережение delta_phi = %.2f град\n', ...
  gamma_base, delta_phi);
fprintf('alpha = %.3f\n', alpha);
fprintf('T1 = %.5f с,  T2 = %.5f с,  K = %.5f\n', T1, T2, K);
fprintf('Сопрягающие частоты ПКУ: w1 = 1/T1 = %.2f рад/с,  w2 = 1/T2 = %.2f рад/с\n', 1/T1, 1/T2);
disp('Передаточная функция ПКУ:');
W_ku

W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

if isstable(W_closed_final)
  fprintf('\nСкорректированная замкнутая САУ устойчива\n');
else
  fprintf('\nСкорректированная замкнутая САУ неустойчива\n');
end

[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);
fprintf('Запас по амплитуде Am = %.2f (%.2f дБ), запас по фазе Pm = %.2f град, Wcp = %.2f рад/с\n', ...
  Am2, 20*log10(Am2), Pm2, Wcp2);

M_est = 1 / sind(Pm2);                         
[M_fact, W_M] = getPeakGain(W_closed_final);    
fprintf('M ~ 1/sin(Pm) = %.3f (оценка), точный пик M = %.3f на w = %.2f рад/с (требуется <= %.2f)\n', ...
  M_est, M_fact, W_M, M_req);

info = stepinfo(W_closed_final);    
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

yesNo = @(b) subsref({'НЕТ','ДА'}, struct('type','{}','subs',{{b+1}}));

fprintf('Соответствие: M %.3f <= %.2f ? %s    sigma %.1f <= %.0f ? %s\n', ...
  M_fact, M_req, yesNo(M_fact <= M_req), sigma_fact, sigma_req, yesNo(sigma_fact <= sigma_req));

fprintf('Сводная таблица показателей качества');
fprintf('%-26s %-14s %-16s %-12s\n', 'Показатель', 'Исходная', 'Скорректиров.', 'Требуется');
fprintf('%-26s %-14s %-16s %-12s\n', 'Устойчивость замкнутой', 'нет', 'да', 'да');
fprintf('%-26s %-14.2f %-16.2f %-12s\n', 'Запас по фазе Pm, град', Pm, Pm2, '-');
fprintf('%-26s %-14s %-16.3f %-12.2f\n', 'Показатель M', '-', M_fact, M_req);
fprintf('%-26s %-14s %-16.2f %-12.0f\n', 'Перерегулирование, %', '-', sigma_fact, sigma_req);
fprintf('%-26s %-14s %-16.4f %-12s\n', 'Время Tпп, с', '-', Tpp_fact, 'min');

w = logspace(-1, 4, 2000);

L_isx = 20*log10(num) - 20*log10(w) ...
      - 20*log10(max(w*Ta, 1)) - 20*log10(max(w*Tb, 1));

L_ku = 20*log10(K) + 20*log10(max(w*T1, 1)) - 20*log10(max(w*T2, 1));
L_zh = L_isx + L_ku;

figure('Name','Асимптотические ЛАЧХ');
subplot(2,1,1);
semilogx(w, L_isx, 'b', w, L_zh, 'r', 'LineWidth', 1.5);
hold on;
xline(wc, 'g:');
yline(0, 'k');
grid on;
ylabel('L, дБ');
legend('L_{исх}', 'L_{ж}', 'w_c', 'Location', 'best');
title('Располагаемая и желаемая асимптотические ЛАЧХ');

subplot(2,1,2);
semilogx(w, L_ku, 'm', 'LineWidth', 1.5);
grid on;
xlabel('\omega, рад/с');
ylabel('L, дБ');
title('ЛАЧХ ПКУ: L_{ку} = L_{ж} - L_{исх}');

figure('Name','ЛАЧХ/ЛФЧХ систем');
bode(W_open, W_ku, W_final);
grid on;
legend('Исходная W', 'ПКУ W_{ку}', 'Скорректированная W_{скор}', 'Location', 'best');
title('ЛАЧХ и ЛФЧХ: исходная, ПКУ, скорректированная');

figure('Name','Переходные характеристики');
subplot(2,1,1);
step(W_closed, 0.5);
grid on;
title('Исходная замкнутая САУ (неустойчива)');

subplot(2,1,2);
step(W_closed_final);
grid on;
title('Скорректированная замкнутая САУ');

drawnow;
figs = findall(0, 'Type', 'figure');
for i = 1:numel(figs)
    exportgraphics(figs(i), sprintf('lab5_fig_%d.png', figs(i).Number), 'Resolution', 300);
end
