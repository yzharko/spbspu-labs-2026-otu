clearvars;
clc;
close all;

K = 10;
den = [2 2 1 1];
time = (0:0.01:16)';
omega = linspace(0,8,4001);
poleFrequency = 1/sqrt(2);
innerRadius = 0.025;
outerRadius = 40;
n = 2500;
dpi = 300;
out = fullfile(fileparts(mfilename('fullpath')),'graphs');
if ~isfolder(out)
    mkdir(out);
end

W = tf(K,den);
Wclosed = feedback(W,1);
denClosed = den;
denClosed(end) = den(end) + K;
models = {W,Wclosed};
names = {'Разомкнутая система','Замкнутая система'};


denominators = {den,denClosed};
for i = 1:2
    a = denominators{i};
    H = [a(2) a(4) 0; a(1) a(3) 0; 0 a(2) a(4)];
    minors = [H(1,1), det(H(1:2,1:2)), det(H)];
    fprintf('\n%s. Матрица Гурвица:\n',names{i});
    disp(H);
    fprintf('Главные миноры: %g, %g, %g\n',minors);
    disp('Полюса:');
    disp(pole(models{i}));
end

low = linspace(0,poleFrequency-innerRadius,n);
high = linspace(poleFrequency+innerRadius,outerRadius,n);
[re,im] = nyquist(W,[low high]);
positive = reshape(complex(re,im),1,[]);
near = positive(1:n);
far = positive(n+1:end);

arc = innerRadius*exp(1i*linspace(-pi/2,pi/2,n));
outerArc = outerRadius*exp(1i*linspace(pi/2,-pi/2,n));
response = @(s) K./polyval(den,s);
branches = {conj(fliplr(far)), response(-1i*poleFrequency+arc), ...
    [conj(fliplr(near(2:end))) near], response(1i*poleFrequency+arc), ...
    far, response(outerArc)};
styles = {'b-','r--','b-','r--','b-','r--'};

phase = unwrap(angle(1 + [branches{:}]));
turns = (phase(end)-phase(1))/(2*pi);
fprintf('Обороты вокруг точки (-1,0), против часовой стрелки: %.4f\n',turns);
assert(abs(turns+2)<1e-6,'Для варианта 8 ожидаются два охвата по часовой стрелке.');

fig = figure('Color','w','Position',[100 100 980 440]);
layout = tiledlayout(fig,1,2);
for i = 1:2
    nexttile;
    hold on;
    for j = 1:numel(branches)
        z = branches{j};
        plot(real(z),imag(z),styles{j},'LineWidth',1.3);
    end
    plot(-1,0,'rx','MarkerSize',10,'LineWidth',2);
    axis equal; grid on;
    xlabel('Re W'); ylabel('Im W');
    if i == 1
        title('Полный контур');
    else
        title('Критическая точка');
        xlim([-5 12]); ylim([-6 6]);
    end
end
exportgraphics(layout,fullfile(out,'nyquist.png'),'Resolution',dpi);

D = polyval(denClosed,1i*omega);
fig = figure('Color','w','Position',[100 100 980 440]);
layout = tiledlayout(fig,1,2);
for i = 1:2
    nexttile;
    plot(real(D),imag(D),'LineWidth',1.5);
    hold on; grid on;
    xline(0); yline(0);
    plot(real(D(1)),imag(D(1)),'go');
    xlabel('Re D'); ylabel('Im D');
    if i == 1
        title('Годограф Михайлова');
    else
        title('Начальный участок');
        xlim([8 12]); ylim([-1 0.5]);
    end
end
exportgraphics(layout,fullfile(out,'mikhailov.png'),'Resolution',dpi);

fig = figure('Color','w','Position',[100 100 900 600]);
layout = tiledlayout(fig,2,1);
for i = 1:2
    nexttile;
    y = step(models{i},time);
    plot(time,y,'LineWidth',1.5);
    grid on;
    title(names{i}); xlabel('t, с'); ylabel('y(t)');
end
exportgraphics(layout,fullfile(out,'step.png'),'Resolution',dpi);
