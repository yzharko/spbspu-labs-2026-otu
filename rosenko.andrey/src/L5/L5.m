s = tf('s');
W0 = 100/(s*(1+s/20)*(1+s/50)*(1+s/500));
F0 = feedback(W0,1);
timeLimit = 0.4;
peakLimit = 1.4;
overshootLimit = 25;
band = 0.02;

zeta = 1/sqrt(2);
b = 50;
wn = b/(2*zeta);
Kv = wn^2/b;
newCorner = 250;
Wd = Kv/(s*(1+s/b)*(1+s/newCorner)*(1+s/500));
C = (Kv/100)*(1+s/20)/(1+s/newCorner);
W = minreal(C*W0,1e-8);
F = feedback(W,1);
assert(~isstable(F0) && isstable(F),'Результат проверки устойчивости не совпал с расчётом.');
initialMargins = allmargin(W0);
wc0 = initialMargins.PMFrequency;
[~,pm,~,wc] = margin(W);

t = (0:0.00005:0.8)';
y = step(F,t);
yInf = dcgain(F);
info = stepinfo(y,t,yInf,'SettlingTimeThreshold',band);
[M,wPeak] = getPeakGain(F,1e-8);
assert(info.SettlingTime <= timeLimit && info.Overshoot <= overshootLimit ...
    && M <= peakLimit,'Нарушены требования к показателям качества варианта 13.');

fprintf('До коррекции: частота среза %.2f рад/с, запас по фазе %.1f град.\n',wc0,initialMargins.PhaseMargin);
fprintf('После коррекции: частота среза %.2f рад/с, запас по фазе %.2f град.\n',wc,pm);
fprintf('Тпп = %.3f с, перерегулирование %.2f %%, M = %.3f при %.2f рад/с\n', ...
    info.SettlingTime,info.Overshoot,M,wPeak);

w = logspace(0,3.3,1400);
R0 = reshape(freqresp(W0,w),1,[]);
Rd = reshape(freqresp(Wd,w),1,[]);
R = reshape(freqresp(W,w),1,[]);
Rf = reshape(freqresp(F,w),1,[]);
assert(max(abs(R./Rd-1)) < 1e-8,'Частотные характеристики полученного и желаемого контуров различаются.');
level = @(z) 20*log10(abs(z));
phaseDeg = @(z) unwrap(angle(z))*180/pi;
cornerLoss = @(b) 20*log10(max(1,w/b));
L0as = 20*log10(100./w)-cornerLoss(20)-cornerLoss(50)-cornerLoss(500);
Ldas = 20*log10(Kv./w)-cornerLoss(50)-cornerLoss(newCorner)-cornerLoss(500);
Lcas = Ldas-L0as;

blue = [0.05 0.27 0.48];
red = [0.70 0.27 0.09];
green = [0.02 0.42 0.30];
newFig = @(name,h) figure('Name',name,'NumberTitle','off','Color','w',...
    'Position',[60 60 850 h],'PaperPositionMode','auto',...
    'DefaultAxesFontSize',13,'DefaultTextFontSize',13);
t0 = (0:0.0002:0.8)';
f1 = newFig('1. Переходная характеристика исходной системы',325);
plot(t0,step(F0,t0),'Color',red,'LineWidth',1.8);
grid on; xlabel('t, с'); ylabel('h_0(t)'); xlim([0 t0(end)]);

f2 = newFig('2. Исходные и желаемые частотные характеристики',480);
subplot(2,1,1);
semilogx(w,level(R0),'--','Color',red,'LineWidth',1.8); hold on;
semilogx(w,level(Rd),'Color',blue,'LineWidth',1.8);
plot([w(1) w(end)],[0 0],':k',[wc0 wc],[0 0],'ok','MarkerSize',5);
xlim([w(1) w(end)]); legend('W_0','W_d','Location','southwest'); grid on; ylabel('L, дБ');
subplot(2,1,2);
semilogx(w,phaseDeg(R0),'--','Color',red,'LineWidth',1.8); hold on;
semilogx(w,phaseDeg(Rd),'Color',blue,'LineWidth',1.8);
plot([w(1) w(end)],[-180 -180],':k');
grid on; xlim([w(1) w(end)]); ylabel('\phi, град'); xlabel('\omega, рад/с');

f3 = newFig('3. Геометрическое вычитание ЛАЧХ',370);
semilogx(w,L0as,'--','Color',red,'LineWidth',1.8); hold on;
semilogx(w,Ldas,'Color',blue,'LineWidth',1.8);
semilogx(w,Lcas,'-.','Color',green,'LineWidth',2.2);
breaks = [20 newCorner];
plot(breaks,20*log10(Kv/100)+[0 20*log10(newCorner/20)],'o','Color',green);
set(gca,'XTick',[1 5 20 50 100 250 500 1500],'XLim',[1 w(end)]);
grid on; xlabel('\omega, рад/с'); ylabel('L, дБ');
legend('L_0','L_d','L_C = L_d - L_0','Location','southwest');

f4 = newFig('4. Переходная характеристика после коррекции',350);
plot(t,y,'Color',blue,'LineWidth',1.8); hold on;
viewEnd = timeLimit;
plot([0 viewEnd],yInf*[1 1],':k');
plot([0 viewEnd],(1-band)*yInf*[1 1],'--','Color',green);
plot([0 viewEnd],(1+band)*yInf*[1 1],'--','Color',green);
plot(info.PeakTime,info.Peak,'o','Color',red,'MarkerFaceColor',red);
plot(info.SettlingTime,interp1(t,y,info.SettlingTime),'s','Color',green,'MarkerFaceColor',green);
grid on; xlim([0 viewEnd]); ylim([0 1.18]); xlabel('t, с'); ylabel('h(t)');

f5 = newFig('5. Частотные характеристики замкнутой системы после коррекции',480);
subplot(2,1,1); semilogx(w,level(Rf),'Color',blue,'LineWidth',1.8); hold on;
plot(wPeak,level(M),'o','Color',red,'MarkerFaceColor',red);
grid on; xlim([w(1) w(end)]); ylim([-110 10]); ylabel('L, дБ');
inset = axes('Position',[0.23 0.665 0.26 0.18]);
peakRange = w <= 35;
semilogx(inset,w(peakRange),level(Rf(peakRange)),'Color',blue,'LineWidth',1.4); hold on;
plot(wPeak,level(M),'o','Color',red,'MarkerFaceColor',red,'MarkerSize',4);
xlim([1 35]); ylim([-0.15 0.5]); grid on; set(inset,'FontSize',10);
subplot(2,1,2); semilogx(w,phaseDeg(Rf),'Color',blue,'LineWidth',1.8);
grid on; xlim([w(1) w(end)]); ylabel('\phi, град'); xlabel('\omega, рад/с');
