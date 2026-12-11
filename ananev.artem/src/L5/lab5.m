clear; clc; close all;


% Вариант W(s) = 100 / (s*(0.05*s+1)*(0.02*s+1)*(0.002*s+1))

%% 1. Исследование исходной САУ
s = tf('s');
W_open   = 100 / (s*(0.05*s + 1)*(0.02*s + 1)*(0.002*s + 1));
W_closed = feedback(W_open, 1);

[num, den] = tfdata(W_open, 'v');
char_eq = den + [0 0 0 0 num(end)];   % s^4*a0 + s^3*a1 + s^2*a2 + s*a3 + a4
a0 = char_eq(1); a1 = char_eq(2); a2 = char_eq(3); a3 = char_eq(4); a4 = char_eq(5);

% Определители Гурвица для полинома 4-го порядка
D1 = a1;
D2 = a1*a2 - a0*a3;
D3 = a3*D2 - a1^2*a4;
D4 = a4*D3;
fprintf('Определители Гурвица: D1=%.6g  D2=%.6g  D3=%.6g  D4=%.6g\n', D1, D2, D3, D4);
fprintf('Полюса замкнутой исходной САУ:\n'); disp(pole(W_closed));

[Am, Pm, Wcg, Wcp] = margin(W_open);
fprintf('Исходные запасы: Pm=%.2f град (wc=%.2f рад/с), Am=%.4f (%.2f дБ) на w=%.2f рад/с\n', ...
    Pm, Wcp, Am, 20*log10(Am), Wcg);

figure('Name','Исходная САУ');
subplot(2,1,1);
step(W_closed, 1.5); grid on;  
title('Переходная функция исходной САУ (неустойчива)');
subplot(2,1,2);
bode(W_open); grid on;
title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

%% 2. Расчёт параметров желаемой ЛАЧХ
M_req     = 1.4;
Tpp_req   = 0.4;
sigma_req = 25;
gamma_req = asind(1/M_req);      


wc_grid = 10 : 0.5 : 200;
best_Tpp = inf; wc = NaN;
for w_c = wc_grid
    [mag_c, ph_c] = bode(W_open, w_c);
    mag_c = squeeze(mag_c); ph_c = squeeze(ph_c);
    d_phi = gamma_req - (180 + ph_c);
    if d_phi <= 0 || d_phi >= 85, continue; end
    al = (1 + sind(d_phi)) / (1 - sind(d_phi));
    t2 = 1 / (w_c*sqrt(al));  t1 = al*t2;
    l_zv = sqrt(1 + (t1*w_c)^2) / sqrt(1 + (t2*w_c)^2);
    k_c  = 1 / (mag_c*l_zv);
    Wcl  = feedback(k_c*tf([t1 1],[t2 1])*W_open, 1);
    if ~isstable(Wcl), continue; end
    inf_c = stepinfo(Wcl);
    if getPeakGain(Wcl) <= M_req + 1e-3 && inf_c.Overshoot <= sigma_req ...
            && inf_c.SettlingTime <= Tpp_req && inf_c.SettlingTime < best_Tpp
        best_Tpp = inf_c.SettlingTime;  wc = w_c;
    end
end
fprintf('\nВыбранная частота среза wc = %.2f рад/с\n', wc);

[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i); ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;             

%% 3. Расчёт ПКУ 
delta_phi = gamma_req - gamma_base;   
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));
T2 = 1 / (wc*sqrt(alpha));
T1 = alpha*T2;
w_ku1 = 1/T1;  w_ku2 = 1/T2;           

L_wc    = 20*log10(mag_i);
L_zv_wc = 20*log10(sqrt(1 + (T1*wc)^2) / sqrt(1 + (T2*wc)^2));
K = 10^((0 - L_wc - L_zv_wc)/20);     
W_ku = K * tf([T1 1], [T2 1]);

fprintf('gamma_req = %.2f град, gamma_base = %.2f град, delta_phi = %.2f град, alpha = %.2f\n', ...
    gamma_req, gamma_base, delta_phi, alpha);
fprintf('K = %.4f, T1 = %.5f с, T2 = %.5f с\n', K, T1, T2);
fprintf('Сопрягающие частоты ПКУ: %.2f и %.2f рад/с\n', w_ku1, w_ku2);

%% 4. Скорректированная САУ
W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);
[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);
fprintf('\nСкорректированная: wc = %.2f рад/с, Pm = %.2f град, Am = %.2f дБ\n', Wcp2, Pm2, 20*log10(Am2));
fprintf('M = 1/sin(Pm) = %.3f (требуется <= %.2f)\n', 1/sind(Pm2), M_req);
fprintf('Пик АЧХ замкнутой САУ: M_peak = %.4f\n', getPeakGain(W_closed_final));

%% 5. Показатели качества переходного процесса
info = stepinfo(W_closed_final);
Tpp_fact = info.SettlingTime;  sigma_fact = info.Overshoot;
yesNo = @(b) subsref({'НЕТ','ДА'}, struct('type','{}','subs',{{b+1}}));
fprintf('Tпп = %.4f с <= %.1f ? %s;  sigma = %.2f %% <= %.0f ? %s\n', ...
    Tpp_fact, Tpp_req, yesNo(Tpp_fact <= Tpp_req), sigma_fact, sigma_req, yesNo(sigma_fact <= sigma_req));

%% 6. Графики
figure('Name','ЛАЧХ/ЛФЧХ систем');
bode(W_open, W_ku, W_final); grid on;
legend('Исходная W','ПКУ W_{ku}','Скорректированная W_{скор}','Location','best');
title('ЛАЧХ и ЛФЧХ — исходная, ПКУ, скорректированная');

figure('Name','Переходная характеристика');
step(W_closed_final); grid on;
title('Переходная характеристика скорректированной замкнутой САУ');

w = logspace(-1, 4, 2000);
asym = @(w, wk) 20*log10(max(w./wk, 1));       % излом +/-20 дБ/дек после wk
L_isx = 20*log10(100) - 20*log10(w) - asym(w,20) - asym(w,50) - asym(w,500);
L_zh  = 20*log10(100*K) - 20*log10(w) + asym(w,w_ku1) - asym(w,20) - asym(w,50) ...
        - asym(w,w_ku2) - asym(w,500);
L_ku  = L_zh - L_isx;

figure('Name','Асимптотические ЛАЧХ');
subplot(2,1,1);
semilogx(w, L_isx, 'b', w, L_zh, 'r', 'LineWidth', 1.5); hold on;
xline(wc, 'g:'); yline(0, 'k'); grid on; ylabel('L, дБ');
legend('L_{исх}', 'L_{ж}', 'Location', 'best');
title('Исходная и желаемая асимптотические ЛАЧХ');
subplot(2,1,2);
semilogx(w, L_ku, 'm', 'LineWidth', 1.5); grid on;
xlabel('\omega, рад/с'); ylabel('L, дБ');
title('ЛАЧХ ПКУ: L_{ку} = L_{ж} - L_{исх}');
