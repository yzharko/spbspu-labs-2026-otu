%% Я обязательно успею в пул работ до 351
clear; clc; close all;

%% 1. Исходные данные
K0  = 2.1;
T   = 0.1;
T1  = 0.2;
T2  = 0.3;
T11 = 0.9;   % для звена №5: T11 >= 2*T2

K_values = [K0/2, K0, 2*K0];
t = (0:0.01:10).';

%% 2. Передаточные функции 11 звеньев
sys = cell(11,1);
sys{1}  = tf(K0, [1 0]);
sys{2}  = tf([K0 0], 1);
sys{3}  = tf(K0, 1);
sys{4}  = tf(K0, [T 1]);
sys{5}  = tf(K0, [T2^2 T11 1]);
sys{6}  = tf(K0, [T2^2 T1 1]);
sys{7}  = tf(K0, [T 0 1]);
sys{8}  = tf(K0, [T 1 0]);
sys{9}  = tf([K0 0], [T 1]);
sys{10} = tf([K0*T K0], 1);
sys{11} = tf([K0*T K0], [1 0]);

%% 3. Аналитические выражения
[h, w] = analyticalResponses(t, K0, T, T1, T2, T11);

%% 4. Переходные характеристики
fig1 = figure('Color','w','Position',[60 60 1350 900]);
tiledlayout(4,3,'TileSpacing','compact','Padding','compact');
for n = 1:11
    nexttile; hold on; grid on;
    for j = 1:numel(K_values)
        [hj, ~] = analyticalResponses(t, K_values(j), T, T1, T2, T11);
        if ~isempty(hj{n})
            plot(t, hj{n}, 'LineWidth', 1.25, ...
                'DisplayName', sprintf('K = %.2g', K_values(j)));
        end
    end
    title(sprintf('%d. %s', n, linkName(n)), 'FontSize', 9);
    xlabel('Время, с'); ylabel('h(t)');
    if n == 1
        legend('Location','northwest','FontSize',7);
    elseif n == 2
        text(0.5,0.5,'h_2(t) = K\delta(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',9);
    elseif n == 10
        text(0.5,0.78,'Регулярная часть: K', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
        text(0.5,0.62,'+ KT\delta(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
    end
end
sgtitle('Переходные характеристики 11 динамических звеньев', 'FontWeight','bold');

%% 5. Импульсные характеристики
fig2 = figure('Color','w','Position',[80 80 1350 900]);
tiledlayout(4,3,'TileSpacing','compact','Padding','compact');
for n = 1:11
    nexttile; hold on; grid on;
    for j = 1:numel(K_values)
        [~, wj] = analyticalResponses(t, K_values(j), T, T1, T2, T11);
        if ~isempty(wj{n})
            plot(t, wj{n}, 'LineWidth', 1.25, ...
                'DisplayName', sprintf('K = %.2g', K_values(j)));
        end
    end
    title(sprintf('%d. %s', n, linkName(n)), 'FontSize', 9);
    xlabel('Время, с'); ylabel('w(t)');
    if n == 1
        legend('Location','northeast','FontSize',7);
    elseif n == 2
        text(0.5,0.5,'w_2(t) = K\delta''(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',9);
    elseif n == 3
        text(0.5,0.5,'w_3(t) = K\delta(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',9);
    elseif n == 9
        text(0.5,0.78,'Регулярная часть', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
        text(0.5,0.62,'+ (K/T)\delta(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
    elseif n == 10
        text(0.5,0.5,'K\delta(t) + KT\delta''(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
    elseif n == 11
        text(0.5,0.78,'Регулярная часть: K', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
        text(0.5,0.62,'+ KT\delta(t)', ...
            'Units','normalized','HorizontalAlignment','center','FontSize',8);
    end
end
sgtitle('Импульсные характеристики 11 динамических звеньев', 'FontWeight','bold');

%% 6. Влияние T на звено №4
T_values = T*[1/5, 1/2, 1, 2, 5];
tT = (0:0.005:5).';
fig3 = figure('Color','w','Position',[100 100 1050 800]);
hold on; grid on;
for j = 1:numel(T_values)
    Tv = T_values(j);
    plot(tT, K0*(1-exp(-tT/Tv)), 'LineWidth', 1.7, ...
        'DisplayName', sprintf('T = %.2f c', Tv));
end
xlabel('Время, с'); ylabel('h_4(t)');
title('Влияние постоянной времени T на апериодическое звено №4');
legend('Location','southeast');
ylim([0 K0*1.08]);

%% 7. Влияние T1 на звено №6
T1_values = [T1, T1/2, T1/5, 0];
t1 = (0:0.01:40).';
fig4 = figure('Color','w','Position',[120 120 1050 900]);
hold on; grid on;
for j = 1:numel(T1_values)
    T1v = T1_values(j);
    alphaV = T1v/(2*T2^2);
    omegaV = sqrt(max(0, 1/T2^2-alphaV^2));
    if T1v == 0
        hT1 = K0*(1-cos(t1/T2));
    else
        hT1 = K0*(1-exp(-alphaV*t1).* ...
            (cos(omegaV*t1)+(alphaV/omegaV)*sin(omegaV*t1)));
    end
    plot(t1, hT1, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('T_1 = %.2f c', T1v));
end
xlabel('Время, с'); ylabel('h_6(t)');
title('Влияние параметра T_1 на колебательное звено №6');
legend('Location','northeast');

%% 8. Проверка регулярных частей импульсных характеристик
% Сравниваются только регулярные части: у №9 это -K/[T(Ts+1)],
% у №11 — K/s; сингулярные delta-слагаемые в w(t) не воспроизводятся.
tImp = linspace(0,10,1001).'; tImp = tImp(2:end);
[~, wImp] = analyticalResponses(tImp, K0, T, T1, T2, T11);
sysImpReg = cell(11,1);
sysImpReg{1}  = sys{1};
sysImpReg{4}  = sys{4};
sysImpReg{5}  = sys{5};
sysImpReg{6}  = sys{6};
sysImpReg{7}  = sys{7};
sysImpReg{8}  = sys{8};
sysImpReg{9}  = tf(-K0/T, [T 1]);
sysImpReg{11} = tf(K0, [1 0]);
impIdx = [1 4 5 6 7 8 9 11];
for n = impIdx
    y = squeeze(impulse(sysImpReg{n}, tImp)); y = y(:);
    err = max(abs(y - wImp{n}(:)));
    fprintf('Звено %2d: eps_max = %.3e\n', n, err);
end

%% 9. Сохранение графиков
outDir = fullfile(pwd, 'L1_results');
if ~exist(outDir, 'dir'), mkdir(outDir); end
print(fig1, fullfile(outDir,'Figure1_transition.png'), '-dpng', '-r200');
print(fig2, fullfile(outDir,'Figure2_impulse.png'), '-dpng', '-r200');
print(fig3, fullfile(outDir,'Figure3_influence_T.png'), '-dpng', '-r200');
print(fig4, fullfile(outDir,'Figure4_influence_T1.png'), '-dpng', '-r200');

%% Локальные функции
function [h,w] = analyticalResponses(t,K,T,T1,T2,T11)
    t = t(:); n = numel(t);
    h = cell(11,1); w = cell(11,1);

    h{1} = K*t;                         w{1} = K*ones(n,1);
    h{2} = [];                          w{2} = [];
    h{3} = K*ones(n,1);                 w{3} = [];
    h{4} = K*(1-exp(-t/T));             w{4} = (K/T)*exp(-t/T);

    D = sqrt(T11^2-4*T2^2);
    l1 = (T11+D)/(2*T2^2);
    l2 = (T11-D)/(2*T2^2);
    h{5} = K*(1-(l1*exp(-l2*t)-l2*exp(-l1*t))/(l1-l2));
    w{5} = K/(T2^2*(l1-l2))*(exp(-l2*t)-exp(-l1*t));

    alpha  = T1/(2*T2^2);
    omegaD = sqrt(max(0,1/T2^2-alpha^2));
    if omegaD > 0
        h{6} = K*(1-exp(-alpha*t).*(cos(omegaD*t)+(alpha/omegaD)*sin(omegaD*t)));
        w{6} = K/(T2^2*omegaD)*exp(-alpha*t).*sin(omegaD*t);
    else
        error('Все плохо.');
    end

    omega = 1/sqrt(T);
    h{7} = K*(1-cos(omega*t));          w{7} = K*omega*sin(omega*t);
    h{8} = K*(t-T*(1-exp(-t/T)));       w{8} = K*(1-exp(-t/T));
    h{9} = (K/T)*exp(-t/T);             w{9} = -(K/T^2)*exp(-t/T);   % регулярная часть
    h{10} = K*ones(n,1);                w{10} = [];                   % регулярная часть
    h{11} = K*(t+T);                    w{11} = K*ones(n,1);          % регулярная часть
end

function name = linkName(n)
    names = {'Интегрирующее','Идеальное дифференцирующее', ...
        'Усилительное','Апериодическое 1-го порядка', ...
        'Апериодическое 2-го порядка','Колебательное', ...
        'Консервативное','Инерционное интегрирующее', ...
        'Реальное дифференцирующее','Форсирующее','Изодромное'};
    name = names{n};
end
