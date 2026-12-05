if ~strcmpi(feature('DefaultCharacterSet'),'UTF-8')
    previousEncoding = feature('DefaultCharacterSet');
    feature('DefaultCharacterSet','UTF-8');
    eval(fileread([mfilename('fullpath') '.m']));
    feature('DefaultCharacterSet',previousEncoding);
    return
end

s = tf('s');
G = 2/(s*(s + 1)*(s + 8));

[Kcr,~,wcr] = margin(G);
Tcr = 2*pi/wcr;
Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;
Czn = pid(Kp,Kp/Ti,Kp*Td);

opts = pidtuneOptions('PhaseMargin',70,'DesignFocus','reference-tracking');
Cauto = pidtune(G,'PID',3,opts);

fprintf('Критическое усиление %.0f, период колебаний %.5f с\n',Kcr,Tcr);
fprintf('Зиглер — Николс: Kp = %.5f, Ti = %.5f с, Td = %.5f с\n',Kp,Ti,Td);
fprintf('Автонастройка: Kp = %.5f, Ki = %.5f, Kd = %.5f\n',Cauto.Kp,Cauto.Ki,Cauto.Kd);

loops = {G, Czn*G, Cauto*G};
names = {'Исходная система','Зиглер — Николс','Автонастройка'};
t = (0:0.001:225)';
y = zeros(length(t),3);
poles = cell(1,3);
for k = 1:3
    H = feedback(loops{k},1);
    poles{k} = pole(H);
    y(:,k) = step(H,t);
    info = stepinfo(y(:,k),t,dcgain(H),'SettlingTimeThreshold',0.02);
    [~,pm,~,wc(k)] = margin(loops{k});
    fprintf('%s: время регулирования %.3f с, перерегулирование %.5g %%, ошибка %.3g, запас по фазе %.2f°\n', ...
        names{k},info.SettlingTime,info.Overshoot,1-dcgain(H),pm);
end

gainRange = [0 Kcr; 0 Inf; 0 Inf];
controllers = {Czn,Cauto};
for k = 1:2
    C = controllers{k};
    gainRange(k+1,1) = max(0,(81*C.Ki - 72*C.Kp)/(2*C.Kp*(9*C.Kd - C.Kp)));
end

figBase = figure;
plot(t,y(:,1),'LineWidth',1.5);
hold on;
plot([0 15],[0.98 0.98],'k:',[0 15],[1.02 1.02],'k:');
axis([0 15 0 1.12]); grid on;
xlabel('Время, с'); ylabel('h(t)');

figCritical = figure;
tc = 0:0.001:5*Tcr;
plot(tc,step(feedback(Kcr*G,1),tc),'LineWidth',1.5);
xlim([0 tc(end)]); grid on;
xlabel('Время, с'); ylabel('h(t)');

figCompare = figure;
bounds = [0 15 0 1.85; 0 4 0.90 1.08];
for k = 1:2
    subplot(2,1,k);
    x = bounds(k,1:2);
    idx = t <= x(2);
    plot(t(idx),y(idx,1),'-.',t(idx),y(idx,2),'--',t(idx),y(idx,3),'-','LineWidth',1.5);
    hold on;
    plot(x,[0.98 0.98],'k:',x,[1.02 1.02],'k:',[1.5 1.5],bounds(k,3:4),'k:');
    axis(bounds(k,:)); grid on;
    xlabel('Время, с'); ylabel('h(t)');
    if k == 1
        legend(names,'Location','northeast');
    end
end
