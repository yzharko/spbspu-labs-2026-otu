clear;
clc;
close all;

s = tf('s');
K = 363;
T1 = 0.1;
T2 = 0.02;
Mmax = 1.5;
sigma_max = 37;
W = K/(s*(T1*s+1)*(T2*s+1));
Wz = feedback(W,1);

D1 = T1+T2;
D2 = D1-K*T1*T2;
D3 = K*D2;

fprintf('ИСХОДНАЯ СИСТЕМА\n');
fprintf('Определители Гурвица: %.6f, %.6f, %.6f\n',D1,D2,D3);
disp('Полюса:');
disp(pole(Wz));
[Gm0,Pm0,Wg0,Wc0] = margin(W);
fprintf('Устойчива: %d\n',isstable(Wz));
fprintf('Частота среза = %.6f рад/с\n',Wc0);
fprintf('Запас по фазе = %.6f град\n',Pm0);
fprintf('Запас по амплитуде = %.6f раз (%.6f дБ)\n',Gm0,20*log10(Gm0));
fprintf('Частота фазы -180 град = %.6f рад/с\n',Wg0);
if ~isstable(Wz)
    fprintf('Tпп, M и перерегулирование не определяются для неустойчивой САУ.\n');
end

t0 = 0:0.0001:0.5;
y0 = step(Wz,t0);
figure('Name','Исходная замкнутая САУ','Color','w');
plot(t0,y0,'LineWidth',1.5);
yline(1,'k:');
grid on;
xlabel('t, с');
ylabel('h(t)');
title('Переходная характеристика исходной САУ');

pm_min = 2*asind(1/(2*Mmax));
plant_pm = @(w) 90-atand(T1*w)-atand(T2*w);
w_limit = fzero(@(w) plant_pm(w)+90-pm_min,[1 1000]);
fprintf('\nМинимальная оценка запаса по фазе = %.6f град\n',pm_min);
fprintf('Верхняя граница частоты среза = %.6f рад/с\n',w_limit);

trials = [40 68;45 71;50 74;53 75.3;53.6 75.6;55 76.5;60 80];
t = 0:0.0001:2;
best_time = Inf;

fprintf('\nПОДБОР ПАРАМЕТРОВ\n');
for i = 1:size(trials,1)
    wc = trials(i,1);
    phi = trials(i,2);
    r = sqrt((1+sind(phi))/(1-sind(phi)));
    Tz = r/wc;
    Tp = 1/(r*wc);
    Kku = 1/(r*abs(evalfr(W,1i*wc)));
    Wtrial = feedback(W*Kku*(Tz*s+1)/(Tp*s+1),1);
    if isstable(Wtrial)
        M = getPeakGain(Wtrial,1e-8);
        info = stepinfo(step(Wtrial,t),t,1,'SettlingTimeThreshold',0.02);
        fprintf('wc = %.2f; phi = %.2f; M = %.6f; sigma = %.4f; Tпп = %.6f\n',wc,phi,M,info.Overshoot,info.SettlingTime);
        if M <= Mmax && info.Overshoot <= sigma_max && info.SettlingTime < best_time
            best_time = info.SettlingTime;
            wc_best = wc;
            phi_best = phi;
        end
    end
end
assert(isfinite(best_time),'Нет допустимой настройки');

wc = wc_best;
phi = phi_best;
r = sqrt((1+sind(phi))/(1-sind(phi)));
Tz = r/wc;
Tp = 1/(r*wc);
wz = 1/Tz;
wp = 1/Tp;
K_target = 1/(r*abs(evalfr(W,1i*wc)));

w = sort(unique([logspace(-1,4,3000) 1/T1 1/T2 wz wc wp]));
L0 = 20*log10(K./w)-10*log10(1+(T1*w).^2)-10*log10(1+(T2*w).^2);
phi0 = -90-atand(T1*w)-atand(T2*w);
Lj = L0+20*log10(K_target)+10*log10(1+(Tz*w).^2)-10*log10(1+(Tp*w).^2);
phij = phi0+atand(Tz*w)-atand(Tp*w);

figure('Name','Исходные и желаемые характеристики','Color','w');
subplot(2,1,1);
semilogx(w,L0,'b',w,Lj,'r','LineWidth',1.5);
yline(0,'k:');
xline(wc,'k:');
grid on;
ylabel('L, дБ');
legend('Исходная','Желаемая','Location','southwest');
title('ЛАЧХ исходной и желаемой САУ');
subplot(2,1,2);
semilogx(w,phi0,'b',w,phij,'r','LineWidth',1.5);
xline(wc,'k:');
grid on;
xlabel('\omega, рад/с');
ylabel('\phi, град');
legend('Исходная','Желаемая','Location','southwest');
title('ЛФЧХ исходной и желаемой САУ');

L0as = 20*log10(K./w)-20*log10(max(1,T1*w))-20*log10(max(1,T2*w));
Ljas = L0as+20*log10(K_target)+20*log10(max(1,w/wz))-20*log10(max(1,w/wp));
Lku = Ljas-L0as;
Kku = 10^(Lku(1)/20);
Wku = Kku*(Tz*s+1)/(Tp*s+1);
Lku_exact = 20*log10(abs(squeeze(freqresp(Wku,w))));

figure('Name','Геометрическое вычитание ЛАЧХ','Color','w');
subplot(2,1,1);
semilogx(w,L0as,'b',w,Ljas,'r','LineWidth',1.5);
yline(0,'k:');
grid on;
ylabel('L, дБ');
legend('Исходная','Желаемая','Location','southwest');
title('Асимптотические ЛАЧХ');
subplot(2,1,2);
semilogx(w,Lku,'b',w,Lku_exact,'--r','LineWidth',1.5);
xline(wz,'k:','\omega_z');
xline(wp,'k:','\omega_p');
grid on;
xlabel('\omega, рад/с');
ylabel('L_{ку}, дБ');
legend('Разность асимптот','Точная ЛАЧХ ПКУ','Location','southeast');
title('ЛАЧХ корректирующего устройства');

fprintf('\nКОРРЕКТИРУЮЩЕЕ УСТРОЙСТВО\n');
fprintf('wc = %.6f рад/с; phi = %.6f град\n',wc,phi);
fprintf('Kку = %.10f; Tz = %.10f с; Tp = %.10f с\n',Kku,Tz,Tp);
fprintf('wz = %.6f рад/с; wp = %.6f рад/с\n',wz,wp);
fprintf('Lисх(wc) = %.6f дБ\n',20*log10(abs(evalfr(W,1i*wc))));
fprintf('Lку(wc) = %.6f дБ\n',20*log10(abs(evalfr(Wku,1i*wc))));
disp(Wku);

Wcorr = Wku*W;
Wzc = feedback(Wcorr,1);
y = step(Wzc,t);
info = stepinfo(y,t,1,'SettlingTimeThreshold',0.02);
[M,wr] = getPeakGain(Wzc,1e-8);
[Gm,Pm,Wg,Wc] = margin(Wcorr);

fprintf('\nСКОРРЕКТИРОВАННАЯ СИСТЕМА\n');
disp('Полюса:');
disp(pole(Wzc));
fprintf('Устойчива: %d\n',isstable(Wzc));
fprintf('Частота среза = %.6f рад/с\n',Wc);
fprintf('Запас по фазе = %.6f град\n',Pm);
fprintf('Запас по амплитуде = %.6f раз (%.6f дБ)\n',Gm,20*log10(Gm));
fprintf('Частота фазы -180 град = %.6f рад/с\n',Wg);
fprintf('Lж(wc) = %.8f дБ\n',20*log10(abs(evalfr(Wcorr,1i*wc))));
fprintf('M = %.6f; резонансная частота = %.6f рад/с\n',M,wr);
fprintf('Tпп = %.6f с\n',info.SettlingTime);
fprintf('Перерегулирование = %.6f %%\n',info.Overshoot);
assert(isstable(Wzc) && M <= Mmax && info.Overshoot <= sigma_max);
disp('Требования выполнены');

figure('Name','Переходные характеристики','Color','w');
subplot(2,1,1);
t_compare = 0:0.0001:0.25;
plot(t_compare,step(Wz,t_compare),'b',t_compare,step(Wzc,t_compare),'r','LineWidth',1.5);
grid on;
xlabel('t, с');
ylabel('h(t)');
legend('Исходная','Скорректированная','Location','best');
title('Сравнение переходных характеристик');
subplot(2,1,2);
plot(t,y,'r','LineWidth',1.5);
yline(1,'k:');
yline([0.98 1.02],'k--');
xline(info.SettlingTime,'k:','T_{пп}');
xlim([0 0.5]);
grid on;
xlabel('t, с');
ylabel('h(t)');
title('Переходная характеристика скорректированной САУ');

H = squeeze(freqresp(Wzc,w));
figure('Name','Скорректированная замкнутая САУ','Color','w');
subplot(2,1,1);
semilogx(w,20*log10(abs(H)),'r','LineWidth',1.5);
hold on;
plot(wr,20*log10(M),'ko','MarkerFaceColor','k');
grid on;
ylabel('L, дБ');
title(sprintf('ЛАЧХ замкнутой САУ, M = %.4f',M));
subplot(2,1,2);
semilogx(w,unwrap(angle(H))*180/pi,'r','LineWidth',1.5);
grid on;
xlabel('\omega, рад/с');
ylabel('\phi, град');
title('ЛФЧХ скорректированной замкнутой САУ');