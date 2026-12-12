clearvars;
close all;
s = tf('s');
Go = 1/(s+1)^2;
sigma_req = 5;
t_p_req = 0.5;
t = (0:0.0002:10)';
out = fullfile(fileparts(mfilename('fullpath')),'graphs');
if ~isfolder(out)
    mkdir(out);
end


H0 = feedback(Go,1);


tInf = 1;
yInf = 1-2/exp(1);
slope = 1/exp(1);
L = tInf-yInf/slope;
T = dcgain(Go)/slope;
Kp = 1.2*T/L;
Ti = 2*L;
Td = L/2;
Czn = pid(Kp,Kp/Ti,Kp*Td);
fprintf('L=%.6f, T=%.6f, Kp=%.6f, Ti=%.6f, Td=%.6f\n',L,T,Kp,Ti,Td);
fig = figure;
plot(t,step(Go,t),t,yInf+slope*(t-tInf),'--',tInf,yInf,'o');
ylim([-0.1 1.2]); xlim([0 6]); grid on;
xlabel('t, с'); ylabel('y(t)'); legend('Объект','Касательная','Перегиб');
exportgraphics(fig,fullfile(out,'reaction.png'),'Resolution',300);


Hz = feedback(Czn*Go,1);


a = fzero(@(x) exp(-x*0.9*t_p_req)-0.02,[0 100]);
Ca = pid(2*a,a,a);
Ct = pidtune(Go,'PID',20,pidtuneOptions('PhaseMargin',85));
loops = {Go,Czn*Go,Ca*Go,Ct*Go};
names = {'Исходная','Зиглер — Николс','Настройка по времени','pidtune'};
fig = figure;
hold on; grid on;
for i = 1:numel(loops)
    H = feedback(loops{i},1);
    y = step(H,t);
    S = stepinfo(y,t,dcgain(H),'SettlingTimeThreshold',0.02);
    [gm,pm] = margin(loops{i});
    fprintf('%s: устойчива=%d, tп=%.4f, sigma=%.3f, e=%.4f, GM=%.2g, PM=%.2f\n',...
        names{i},isstable(H),S.SettlingTime,S.Overshoot,1-dcgain(H),gm,pm);
    fprintf('Требования выполнены: %d\n',S.SettlingTime<=t_p_req && S.Overshoot<=sigma_req);
    disp(pole(H));
    plot(t,y,'DisplayName',names{i},'LineWidth',1.4);
end
disp(Ct);
xlim([0 5]); xlabel('t, с'); ylabel('y(t)'); legend('Location','best');
exportgraphics(fig,fullfile(out,'comparison.png'),'Resolution',300);
