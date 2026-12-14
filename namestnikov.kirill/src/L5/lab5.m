clearvars;
close all;
K = 363;
T1 = 0.1;
T2 = 0.02;
Tp = T2/10;
Mlimit = 1.5;
sigmaLimit = 37;
time = (0:0.0001:0.6)';
omega = logspace(-1,5,5000);
cutoffs = 10:0.1:100;
dpi = 300;
out = fullfile(fileparts(mfilename('fullpath')),'graphs');
if ~isfolder(out)
    mkdir(out);
end
s = tf('s');
W = K/(s*(1+T1*s)*(1+T2*s));
H0 = feedback(W,1);
disp('Полюса исходной замкнутой системы:');
disp(pole(H0));
[~,pm0,~,wc0] = margin(W);
fprintf('До коррекции: частота среза %.3f рад/с, запас по фазе %.2f град.\n',wc0,pm0);


bestTime = Inf;
for wc = cutoffs
    gain = wc*hypot(1,T2*wc)*hypot(1,Tp*wc);
    target = gain/(s*(1+T2*s)*(1+Tp*s));
    H = feedback(target,1);
    if ~isstable(H) || getPeakGain(H,1e-7)>Mlimit
        continue
    end
    y = step(H,time);
    last = find(abs(y-1)>0.02,1,'last');
    if last==numel(time) || 100*(max(y)-1)>sigmaLimit
        continue
    end
    if time(last+1)<bestTime
        bestTime = time(last+1);
        bestGain = gain;
        bestCutoff = wc;
    end
end
assert(isfinite(bestTime),'Допустимый регулятор не найден.');
k = bestGain/K;
C = k*(1+T1*s)/(1+Tp*s);
Wd = minreal(C*W);
H = feedback(Wd,1);
[~,pm,~,wc] = margin(Wd);
y = step(H,time);
fprintf('k = %.8f, срез %.3f рад/с, запас %.2f град.\n',k,wc,pm);
fprintf('Тпп = %.4f с, перерегулирование %.3f %%, M = %.5f\n', ...
    bestTime,100*(max(y)-1),getPeakGain(H,1e-7));
disp('Полюса после коррекции:'); disp(pole(H));


groups = {{W,Wd},{H}};
labels = {{'Исходная','Желаемая'},{'Замкнутая после коррекции'}};
files = {'open','closed'};
for j = 1:2
    fig = figure('Color','w');
    layout = tiledlayout(fig,2,1);
    axL = nexttile; hold(axL,'on'); grid(axL,'on');
    axP = nexttile; hold(axP,'on'); grid(axP,'on');
    for i = 1:numel(groups{j})
        [mag,phase] = bode(groups{j}{i},omega);
        semilogx(axL,omega,20*log10(mag(:)),'DisplayName',labels{j}{i});
        semilogx(axP,omega,phase(:),'DisplayName',labels{j}{i});
    end
    set([axL axP],'XScale','log');
    ylabel(axL,'L, дБ'); ylabel(axP,'Фаза, град'); xlabel(axP,'ω, рад/с');
    legend(axL,'Location','best'); legend(axP,'Location','best');
    exportgraphics(layout,fullfile(out,[files{j} '.png']),'Resolution',dpi);
end


bend = @(x) 20*log10(max(1,x));
L0 = 20*log10(K./omega)-bend(T1*omega)-bend(T2*omega);
Ld = 20*log10(bestGain./omega)-bend(T2*omega)-bend(Tp*omega);
figure('Color','w');
semilogx(omega,L0,'--',omega,Ld,'-.',omega,Ld-L0,'LineWidth',1.4);
grid on; xlabel('ω, рад/с'); ylabel('L, дБ');
legend('Исходная','Желаемая','ПКУ','Location','best');
exportgraphics(gca,fullfile(out,'asym.png'),'Resolution',dpi);


models = {H0,H}; names = {'До коррекции','После коррекции'};
limits = [0.4 0.25];
fig = figure('Color','w'); layout = tiledlayout(fig,1,2);
for i = 1:2
    nexttile;
    t = time(time<=limits(i));
    plot(t,step(models{i},t),'LineWidth',1.4); grid on;
    xlabel('t, с'); ylabel('y(t)'); title(names{i});
    if i==2
        yline(0.98,':'); yline(1.02,':');
    end
end
exportgraphics(layout,fullfile(out,'step.png'),'Resolution',dpi);
