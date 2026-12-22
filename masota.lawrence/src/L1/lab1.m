%% OTU - Laboratory work 1, variant 14
% Masota Laurence Sixtus, group 5130904/30105
% Dynamic elements: analytical Laplace transforms, responses, validation.
% Requires: Symbolic Math Toolbox and Control System Toolbox.
% Run this file from the MATLAB Editor. All output figures go to ./figures.
clearvars; clc; close all;

%% 1. Individual parameters
p.K = 3.5;
p.T = 1.2;
p.T1 = 1.4;
p.T2 = 1.8;
% The variant T1=1.4 belongs to the oscillatory second-order element.
% Element 5 must obey T1a >= 2*T2, so use critical damping:
p.T1a = 2*p.T2;  % = 3.6, not a replacement of the assigned T1

assert(p.T1 < 2*p.T2, 'Element 6 must be oscillatory');
assert(p.T1a >= 2*p.T2, 'Element 5 must be aperiodic');

baseDir = fileparts(mfilename('fullpath'));
outDir = fullfile(baseDir, 'figures');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 2. Laplace and inverse Laplace transforms
syms s t
K  = sym(p.K);
T  = sym(p.T);
T1 = sym(p.T1);
T2 = sym(p.T2);
T1a = sym(p.T1a);

names = { ...
    'Интегрирующее', ...
    'Дифференцирующее идеальное', ...
    'Усилительное', ...
    'Апериодическое 1-го порядка', ...
    'Апериодическое 2-го порядка', ...
    'Колебательное', ...
    'Консервативное', ...
    'Инерционное интегрирующее', ...
    'Реальное дифференцирующее', ...
    'Форсирующее 1-го порядка', ...
    'Изодромное'};

W = sym(zeros(1,11));
W(1)  = K/s;
W(2)  = K*s;
W(3)  = K;
W(4)  = K/(T*s + 1);
W(5)  = K/(T2^2*s^2 + T1a*s + 1);
W(6)  = K/(T2^2*s^2 + T1*s + 1);
W(7)  = K/(T*s^2 + 1);
W(8)  = K/(s*(T*s + 1));
W(9)  = K*s/(T*s + 1);
W(10) = K*(T*s + 1);
W(11) = K*(T*s + 1)/s;

Ustep = laplace(heaviside(t), t, s); % 1/s
Uimp  = laplace(dirac(t), t, s);     % 1
fprintf('U_step(s) = %s; U_impulse(s) = %s\n', char(Ustep), char(Uimp));

logPath = fullfile(outDir, 'symbolic_results.txt');
fid = fopen(logPath,'w');
assert(fid ~= -1, 'Cannot create symbolic_results.txt');
fprintf(fid, 'Variant 14: K=%.3f T=%.3f T1=%.3f T2=%.3f T1a=%.3f\n', ...
    p.K,p.T,p.T1,p.T2,p.T1a);
fprintf(fid, 'U_step(s)=%s; U_impulse(s)=%s\n\n',char(Ustep),char(Uimp));
for j = 1:11
    Ystep = simplify(W(j)*Ustep);
    Yimp  = simplify(W(j)*Uimp);
    h = simplify(ilaplace(Ystep,s,t));
    w = simplify(ilaplace(Yimp,s,t));
    fprintf(fid, '%02d. %s\nW(s)=%s\nY_step(s)=%s\nh(t)=%s\n', ...
        j,names{j},char(W(j)),char(Ystep),char(h));
    fprintf(fid, 'Y_impulse(s)=%s\nw(t)=%s\n\n',char(Yimp),char(w));
end
fclose(fid);

%% 3. Independent time-domain formulas for plotting (t>=0)
% Singular terms (Dirac delta and its derivative) are shown as TEXT, not
% misleading finite-height peaks. A delta impulse has no finite height.
dt = 0.02;
tGrid = 0:dt:30;
alpha = p.T1/(2*p.T2^2);
omega = sqrt(4*p.T2^2-p.T1^2)/(2*p.T2^2);

h = zeros(11,numel(tGrid));
w = zeros(11,numel(tGrid));
h(1,:) = p.K*tGrid;
w(1,:) = p.K;
% 2: h=K*delta(t), w=K*delta'(t); continuous parts are zero.
h(3,:) = p.K;
% 3: w=K*delta(t)
h(4,:) = p.K*(1-exp(-tGrid/p.T));
w(4,:) = (p.K/p.T)*exp(-tGrid/p.T);
h(5,:) = p.K*(1-(1+tGrid/p.T2).*exp(-tGrid/p.T2));
w(5,:) = (p.K/p.T2^2)*tGrid.*exp(-tGrid/p.T2);
h(6,:) = p.K*(1-exp(-alpha*tGrid).*(cos(omega*tGrid) ...
                      +(alpha/omega)*sin(omega*tGrid)));
w(6,:) = (p.K/(p.T2^2*omega))*exp(-alpha*tGrid).*sin(omega*tGrid);
h(7,:) = p.K*(1-cos(tGrid/sqrt(p.T)));
w(7,:) = (p.K/sqrt(p.T))*sin(tGrid/sqrt(p.T));
h(8,:) = p.K*(tGrid-p.T*(1-exp(-tGrid/p.T)));
w(8,:) = p.K*(1-exp(-tGrid/p.T));
h(9,:) = (p.K/p.T)*exp(-tGrid/p.T);
w(9,:) = -(p.K/p.T^2)*exp(-tGrid/p.T); % +K/T*delta(t)
h(10,:) = p.K;                        % +K*T*delta(t)
% 10: w=K*delta(t)+K*T*delta'(t)
h(11,:) = p.K*(p.T+tGrid);
w(11,:) = p.K;                       % +K*T*delta(t)

singularH = {'', 'K delta(t)', '', '', '', '', '', '', '', ...
             'K*T delta(t)', ''};
singularW = {'', 'K delta''(t)', 'K delta(t)', '', '', '', '', '', ...
             '(K/T) delta(t)', 'K delta(t) + K*T delta''(t)', ...
             'K*T delta(t)'};

%% 4. Numeric MATLAB transfer functions for regular (non-impulsive) tests
G = cell(1,11);
G{1}  = tf(p.K,[1 0]);
G{3}  = tf(p.K,1);
G{4}  = tf(p.K,[p.T 1]);
G{5}  = tf(p.K,[p.T2^2 p.T1a 1]);
G{6}  = tf(p.K,[p.T2^2 p.T1 1]);
G{7}  = tf(p.K,[p.T 0 1]);
G{8}  = tf(p.K,[p.T 1 0]);
G{9}  = tf(p.K*[1 0],[p.T 1]);
G{11} = tf(p.K*[p.T 1],[1 0]);
% 2 and 10 are improper. No artificial low-pass replacement is used.

figure('Name','All step responses','Color','w','Position',[50 70 1600 900]);
tiledlayout(3,4,'Padding','compact','TileSpacing','compact');
maxStepError = nan(1,11);
for j = 1:11
    ax = nexttile;
    plot(ax,tGrid,h(j,:),'b','LineWidth',1.4); hold(ax,'on');
    if ~isempty(G{j})
        yCheck = step(G{j},tGrid);
        yCheck = yCheck(:)';
        plot(ax,tGrid,yCheck,'r--','LineWidth',1.1);
        maxStepError(j) = max(abs(h(j,:)-yCheck));
    end
    if ~isempty(singularH{j})
        text(ax,0.03,0.9,['Singular: ' singularH{j}], ...
            'Units','normalized','Color',[0.6 0.12 0.12], ...
            'FontSize',9,'Interpreter','none');
    end
    title(ax,sprintf('%02d. %s',j,names{j}),'FontSize',10);
    xlabel(ax,'t, s'); ylabel(ax,'h(t)'); grid(ax,'on');
    hold(ax,'off');
end
ax=nexttile; axis(ax,'off');
text(ax,0,0.85,'Blue: analytical formula','FontSize',11);
text(ax,0,0.68,'Red dashed: Control System Toolbox','FontSize',11);
text(ax,0,0.46,'delta(t) is annotated, not given a finite height.','FontSize',10);
sgtitle('Переходные характеристики 11 звеньев, вариант 14');
exportgraphics(gcf,fullfile(outDir,'01_step_responses.png'),'Resolution',180);

%% 5. Impulse responses: continuous parts and exact distribution notes
figure('Name','All impulse responses','Color','w','Position',[50 70 1600 900]);
tiledlayout(3,4,'Padding','compact','TileSpacing','compact');
maxImpulseError = nan(1,11);
regularImpulseModels = [1 4 5 6 7 8];
for j = 1:11
    ax = nexttile;
    plot(ax,tGrid,w(j,:),'b','LineWidth',1.4); hold(ax,'on');
    if ismember(j,regularImpulseModels)
        zCheck = impulse(G{j},tGrid);
        zCheck = zCheck(:)';
        plot(ax,tGrid,zCheck,'r--','LineWidth',1.1);
        maxImpulseError(j) = max(abs(w(j,:)-zCheck));
    end
    if ~isempty(singularW{j})
        text(ax,0.02,0.9,['Singular: ' singularW{j}], ...
            'Units','normalized','Color',[0.6 0.12 0.12], ...
            'FontSize',9,'Interpreter','none');
    end
    title(ax,sprintf('%02d. %s',j,names{j}),'FontSize',10);
    xlabel(ax,'t, s'); ylabel(ax,'w(t)'); grid(ax,'on');
    hold(ax,'off');
end
ax=nexttile; axis(ax,'off');
text(ax,0,0.85,'Solid: analytical regular component','FontSize',11);
text(ax,0,0.68,'Dashed: Toolbox check (strictly proper)','FontSize',11);
text(ax,0,0.46,'Singular components listed in red text.','FontSize',10);
sgtitle('Импульсные характеристики: регулярные и сингулярные части');
exportgraphics(gcf,fullfile(outDir,'02_impulse_responses.png'),'Resolution',180);

%% 6. Parameter experiments: gain K and time constant T (element 4)
tFine = 0:0.01:30;
Kvalues = p.K*[0.5 1 1.5 2];
figure('Name','Effect of K','Color','w','Position',[140 120 1000 550]);
hold on; grid on;
for q = 1:numel(Kvalues)
    kval = Kvalues(q);
    plot(tFine,kval*(1-exp(-tFine/p.T)), 'LineWidth',1.7, ...
        'DisplayName',sprintf('K=%.3g',kval));
end
xlabel('t, s'); ylabel('h(t)'); title('Звено №4: влияние коэффициента K');
legend('Location','southeast'); hold off;
exportgraphics(gcf,fullfile(outDir,'03_gain_effect.png'),'Resolution',180);

Tvalues = p.T*[0.2 0.5 1 2 5];
figure('Name','Effect of T','Color','w','Position',[140 120 1000 550]);
hold on; grid on;
for q = 1:numel(Tvalues)
    tc = Tvalues(q);
    plot(tFine,p.K*(1-exp(-tFine/tc)), 'LineWidth',1.7, ...
        'DisplayName',sprintf('T=%.3g s',tc));
end
xlabel('t, s'); ylabel('h(t)'); title('Звено №4: влияние постоянной времени T');
legend('Location','southeast'); hold off;
exportgraphics(gcf,fullfile(outDir,'04_time_effect.png'),'Resolution',180);

%% 7. Колебательное: decrease T1 with K and T2 fixed
T1values = p.T1*[1 0.5 0.25 0.125];
tLong = 0:0.05:160;
figure('Name','Effect of T1','Color','w','Position',[140 120 1100 590]);
hold on; grid on;
for q = 1:numel(T1values)
    t1 = T1values(q);
    aj = t1/(2*p.T2^2);
    oj = sqrt(4*p.T2^2-t1^2)/(2*p.T2^2);
    yj = p.K*(1-exp(-aj*tLong).*(cos(oj*tLong)+(aj/oj)*sin(oj*tLong)));
    plot(tLong,yj,'LineWidth',1.35,'DisplayName',sprintf('T1=%.3g s',t1));
end
yline(p.K,'k:','K (target)','HandleVisibility','off');
xlabel('t, s'); ylabel('h(t)');
title('Колебательное: decreasing damping parameter T1');
legend('Location','northeast'); hold off;
exportgraphics(gcf,fullfile(outDir,'05_damping_effect.png'),'Resolution',180);

%% 8. Numerical indicators and independent verification
fprintf('\nParameters: K=%.2f, T=%.2f, T1=%.2f, T2=%.2f, T1a=%.2f\n', ...
    p.K,p.T,p.T1,p.T2,p.T1a);
fprintf('Element 4: t95 = %.3f s; t98 = %.3f s\n', ...
    p.T*log(20),p.T*log(50));
fprintf('\nElement 6 (overshoot and approx. 2%% settling time):\n');
for q = 1:numel(T1values)
    t1=T1values(q);
    zeta=t1/(2*p.T2);
    a=t1/(2*p.T2^2);
    overshoot=100*exp(-pi*zeta/sqrt(1-zeta^2));
    fprintf('T1=%7.3f; zeta=%7.4f; overshoot=%7.2f%%; t_s~%8.2f s\n', ...
        t1,zeta,overshoot,4/a);
end
fprintf('\nMaximum discrepancy: analytical vs Toolbox (samples):\n');
for j = 1:11
    if ~isnan(maxStepError(j))
        fprintf('element %02d: step %.3g\n',j,maxStepError(j));
    end
    if ~isnan(maxImpulseError(j))
        fprintf('element %02d: impulse %.3g\n',j,maxImpulseError(j));
    end
end
fprintf('Graphs and symbolic output saved to: %s\n',outDir);
