clear; clc; close all;

% по моему варианту 6: W(s) = 900 / (s * (0.08*s + 1) * (0.02*s + 1))

num = 900;
den = [0.0016  0.1  1  0];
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

[Am, Pm, Wcg, Wcp] = margin(W_open);
fprintf('Исходные запасы: Am=%.4f (%.2f дБ), Pm=%.2f град, Wcp=%.2f рад/с\n', ...
    Am, 20*log10(Am), Pm, Wcp);

figure('Name','Исходная САУ');
subplot(2,1,1);
step(W_closed, 0.5); % ограничение времени до 0.5 с, тк система неустойчива
title('Переходная функция исходной САУ (неустойчива)');
grid on;
subplot(2,1,2);
bode(W_open); grid on; 
title('ЛАЧХ/ЛФЧХ исходной разомкнутой САУ');

M_req = 1.5;
sigma_req = 37;

gamma_req = asind(1 / M_req);

wc_grid = 10 : 0.5 : 75;
best_Tpp = inf;
wc = NaN;

for w_cand = wc_grid
    [mag_c, ph_c] = bode(W_open, w_cand);
    mag_c = squeeze(mag_c);
    ph_c = squeeze(ph_c);
    
    gamma_b = 180 + ph_c;
    d_phi = gamma_req - gamma_b;
    
    if d_phi <= 0 || d_phi >= 85
        continue;
    end
    
    alp = (1 + sind(d_phi)) / (1 - sind(d_phi));
    t2 = 1 / (w_cand * sqrt(alp));
    t1 = alp * t2;
    
    l_wc = 20 * log10(mag_c);
    l_zv = 20 * log10(sqrt(1 + (t1 * w_cand)^2) / sqrt(1 + (t2 * w_cand)^2));
    k_cand = 10^((-l_wc - l_zv) / 20);
    
    W_sys_cand = k_cand * tf([t1 1], [t2 1]) * W_open;
    W_cl_cand = feedback(W_sys_cand, 1);
    
    if isstable(W_cl_cand)
        [~, pm_c] = margin(W_sys_cand);
        m_c = 1 / sind(pm_c);
        st_info = stepinfo(W_cl_cand);
        
        if (m_c <= M_req + 1e-3) && (st_info.Overshoot <= sigma_req)
            if st_info.SettlingTime < best_Tpp
                best_Tpp = st_info.SettlingTime;
                wc = w_cand;
            end
        end
    end
end

[mag_i, ph_i] = bode(W_open, wc);
mag_i = squeeze(mag_i); 
ph_i = squeeze(ph_i);
gamma_base = 180 + ph_i;

delta_phi = gamma_req - gamma_base;
alpha = (1 + sind(delta_phi)) / (1 - sind(delta_phi));

T2 = 1 / (wc * sqrt(alpha));
T1 = alpha * T2;

w_ku1 = 1 / T1;
w_ku2 = 1 / T2;

L_wc = 20*log10(mag_i);
L_zv_wc = 20*log10(sqrt(1+(T1*wc)^2) / sqrt(1+(T2*wc)^2));
L_K = 0 - L_wc - L_zv_wc;
K = 10^(L_K/20);

W_ku = K * tf([T1 1], [T2 1]);

fprintf('\n--- Параметры синтезированного ПКУ ---\n');
fprintf('Желаемая частота среза wc = %.2f рад/с\n', wc);
fprintf('Требуемый запас по фазе gamma_req = %.2f град\n', gamma_req);
fprintf('Добавочное опережение delta_phi = %.2f град (alpha = %.2f)\n', delta_phi, alpha);
fprintf('K = %.4f, T1 = %.5f с, T2 = %.5f с\n', K, T1, T2);
fprintf('Сопрягающие частоты ПКУ: w1 = %.2f рад/с, w2 = %.2f рад/с\n', w_ku1, w_ku2);

W_final = W_ku * W_open;
W_closed_final = feedback(W_final, 1);

[Am2, Pm2, Wcg2, Wcp2] = margin(W_final);

M_fact = 1 / sind(Pm2);
fprintf('\n--- Проверка скорректированной САУ ---\n');
fprintf('Фактический запас по фазе Pm = %.2f град (частота среза Wcp = %.2f рад/с)\n', Pm2, Wcp2);
fprintf('Фактическое M = 1/sin(Pm) = %.2f (требуется <= %.2f)\n', M_fact, M_req);

info = stepinfo(W_closed_final);
Tpp_fact = info.SettlingTime;
sigma_fact = info.Overshoot;

yesNo = @(b) subsref({'НЕТ','ДА'}, struct('type','{}', 'subs', {{b+1}}));

fprintf('Время переходного процесса Tпп = %.4f с (макс. быстродействие)\n', Tpp_fact);
fprintf('Перерегулирование sigma = %.2f%% <= %.0f%% ? %s\n', ...
    sigma_fact, sigma_req, yesNo(sigma_fact <= sigma_req));

figure('Name','ЛАЧХ/ЛФЧХ систем');
bode(W_open, W_ku, W_final); grid on;
legend('Исходная W','ПКУ W_{ku}','Скорректированная W_{скор}','Location','best');
title('ЛАЧХ и ЛФЧХ — исходная, ПКУ, скорректированная');

figure('Name','Переходная характеристика скорректированной САУ');
step(W_closed_final); grid on;
title('Переходная характеристика скорректированной замкнутой САУ');

[M_peak, w_peak] = getPeakGain(W_closed_final);
fprintf('Точный пик АЧХ замкнутой САУ: M_peak = %.4f на частоте w = %.2f рад/с\n', M_peak, w_peak);
fprintf('Передаточная функция ПКУ: W_ku(s) = %.4f * (%.5f*s + 1) / (%.5f*s + 1)\n', K, T1, T2);

w = logspace(-1, 4, 2000);
L_isx = 20*log10(900) - 20*log10(w) ...
      - 20*log10(max(w/12.5, 1)) - 20*log10(max(w/50, 1));
L_zh  = 20*log10(900*K) - 20*log10(w) + 20*log10(max(w*T1, 1)) ...
      - 20*log10(max(w/12.5, 1)) - 20*log10(max(w/50, 1)) - 20*log10(max(w*T2, 1));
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
