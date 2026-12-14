clear;
clc;
close all;

s = tf('s');
W_open = 40/(s*(0.04*s^2 + 1.2*s + 1));
W_closed = feedback(W_open,1);

fprintf('Исходная САУ. Полюса:\n');
disp(pole(W_closed));
fprintf('Устойчива: %s\n',yesNo(isstable(W_closed)));

t = 0:0.00001:0.1;
figure('Name','Исходная САУ');
step(W_closed,t); grid on;
title('Переходная характеристика исходной САУ');

Tpp_req = 0.1;
M_req = 1.4;
sigma_req = 30;

wc = 500;
phi = [61 75];
alpha = (1+sind(phi))./(1-sind(phi));
T2 = 1./(wc*sqrt(alpha));
T1 = alpha.*T2;

W_shape = tf(conv([T1(1) 1],[T1(2) 1]), ...
             conv([T2(1) 1],[T2(2) 1]))*W_open;
K = 1/abs(evalfr(W_shape,1i*wc));
W_ku = K*tf(conv([T1(1) 1],[T1(2) 1]), ...
            conv([T2(1) 1],[T2(2) 1]));
W_final = W_ku*W_open;
W_closed_final = feedback(W_final,1);

fprintf('\nПКУ:\n');
fprintf('K = %.6f\n',K);
fprintf('alpha = %.6f; %.6f\n',alpha(1),alpha(2));
fprintf('T1 = %.9f; %.9f с\n',T1(1),T1(2));
fprintf('T2 = %.9f; %.9f с\n',T2(1),T2(2));

t = 0:0.000001:0.1;
y = step(W_closed_final,t);
info = stepinfo(y,t,1,'SettlingTimeThreshold',0.02);
[M,wm] = getPeakGain(W_closed_final,1e-8);

fprintf('\nСкорректированная САУ:\n');
fprintf('Устойчива: %s\n',yesNo(isstable(W_closed_final)));
fprintf('M = %.6f при w = %.3f рад/с\n',M,wm);
fprintf('Tпп = %.6f с; sigma = %.3f %%\n', ...
    info.SettlingTime,info.Overshoot);

w = logspace(-2,4,1500);
L0 = 20*log10(squeeze(bode(W_open,w)));
Lku = 20*log10(squeeze(bode(W_ku,w)));

Ta = sort(1./abs(roots([0.04 1.2 1])));
L0_asym = 20*log10(40./w) ...
    - 20*log10(max(1,w*Ta(1))) ...
    - 20*log10(max(1,w*Ta(2)));
Lku_asym = 20*log10(K) ...
    + 20*log10(max(1,w*T1(1))) - 20*log10(max(1,w*T2(1))) ...
    + 20*log10(max(1,w*T1(2))) - 20*log10(max(1,w*T2(2)));

figure('Name','ЛАЧХ и ЛФЧХ');
subplot(2,1,1);
bode(W_open,W_ku,W_final); grid on;
legend('Исходная','ПКУ','Скорректированная','Location','best');
title('ЛАЧХ и ЛФЧХ исходной системы, ПКУ и скорректированной системы');

figure('Name','Геометрическое вычитание');
semilogx(w,Lku_asym,'b',w,Lku,'--r','LineWidth',1.4);
grid on; xlabel('\omega, рад/с'); ylabel('L_{ку}, дБ');
legend('Асимптотическая ЛАЧХ ПКУ','Точная ЛАЧХ ПКУ','Location','best');
title('Геометрическое вычитание ЛАЧХ');

figure('Name','Переходные характеристики');
subplot(2,1,1);
step(W_closed,W_closed_final,t); grid on;
legend('Исходная САУ','Скорректированная САУ','Location','best');
title('Переходные характеристики замкнутых систем');
subplot(2,1,2);
plot(t,y,'r'); hold on;
yline(1,':k'); yline([0.98 1.02],'--k');
grid on; xlim([0 0.1]);
xlabel('t, с'); ylabel('h(t)');
title('Переходная характеристика скорректированной САУ');

figure('Name','Замкнутая скорректированная САУ');
bode(W_closed_final,w); grid on;
title('Частотные характеристики замкнутой скорректированной САУ');

function out = yesNo(value)
if value
    out = 'ДА';
else
    out = 'НЕТ';
end
end
