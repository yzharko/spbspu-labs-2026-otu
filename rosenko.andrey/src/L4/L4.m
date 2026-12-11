num = 2;
den = [1 5 5 3 1];
W = tf(num,den);
Phi = feedback(W,1);
[~,denClosed] = tfdata(Phi,'v');

polynomials = [den; denClosed];
systemNames = {'Разомкнутая система','Замкнутая система'};
for systemIndex = 1:2
    a = polynomials(systemIndex,:);
    H = [a(2) a(4) 0    0;
         a(1) a(3) a(5) 0;
         0    a(2) a(4) 0;
         0    a(1) a(3) a(5)];
    minors = zeros(1,4);
    for k = 1:4
        minors(k) = det(H(1:k,1:k));
    end
    fprintf('\n%s\n',systemNames{systemIndex});
    disp('Угловые миноры матрицы Гурвица:'); disp(minors);
    disp('Полюсы системы:'); disp(roots(a));
end

w = [0 logspace(-3,3,6000)];
[re,im] = nyquist(W,w);
z = squeeze(re) + 1i*squeeze(im);
z = z(:).';
fullContour = [0 conj(z(end:-1:2)) z 0];
phase = unwrap(angle(1+fullContour));
nClockwise = -round((phase(end)-phase(1))/(2*pi));
pRight = sum(real(roots(den)) > 0);
fprintf('Число охватов точки (-1, 0) по часовой стрелке: %d\n',nClockwise);
fprintf('Число правых полюсов замкнутой системы: %d\n',pRight+nClockwise);

blue = [0.00 0.30 0.55];
orange = [0.72 0.30 0.06];
crossW = sqrt(den(4)/den(2));
crossZ = real(num/polyval(den,1i*crossW));
fNyquist = figure('Name','Nyquist','Color','w','Position',[80 100 900 410]);
for panel = 1:2
    subplot(1,2,panel); hold on; grid on; box on;
    if panel == 1
        axis([-2.5 2.5 -2.5 2.5]);
    else
        axis([-1.55 -0.75 -0.4 0.4]);
    end
    axis square;
    plot(xlim,[0 0],':','Color',[.45 .45 .45]);
    plus = plot(real(z),imag(z),'-','Color',blue,'LineWidth',1.8);
    minus = plot(real(z),-imag(z),'--','Color',orange,'LineWidth',1.6);
    plot(-1,0,'kx','LineWidth',2,'MarkerSize',10);
    plot(crossZ,0,'ko','MarkerSize',5,'MarkerFaceColor','w');
    if panel == 1
        pair = interp1(w,z,[.39 .44]);
        drawArrow(pair,blue); drawArrow(conj(fliplr(pair)),orange);
        legend([plus minus],{'\omega > 0','\omega < 0'}, ...
               'Location','northwest','FontSize',10);
    else
        pair = interp1(w,z,[.785 .804]);
        drawArrow(pair,blue); drawArrow(conj(fliplr(pair)),orange);
    end
    xlabel('Re W(j\omega)'); ylabel('Im W(j\omega)');
    set(gca,'FontName','Arial','FontSize',12);
end

wm = linspace(0,3,2500);
D = polyval(denClosed,1i*wm);
fMikhailov = figure('Name','Mikhailov','Color','w','Position',[80 100 900 390]);
for panel = 1:2
    subplot(1,2,panel); hold on; grid on; box on;
    if panel == 1
        axis([-1.2 3.4 -1.4 1.25]);
        arrowW = [.38 .47];
    else
        axis([-7 43 -135 10]);
        arrowW = [2.65 2.73];
    end
    plot(xlim,[0 0],':','Color',[.35 .35 .35]);
    plot([0 0],ylim,':','Color',[.35 .35 .35]);
    plot(real(D),imag(D),'Color',blue,'LineWidth',1.8);
    plot(real(D(1)),0,'ko','MarkerFaceColor','w','MarkerSize',5);
    plot(0,0,'k+','MarkerSize',8,'LineWidth',1.2);
    drawArrow(polyval(denClosed,1i*arrowW),blue);
    xlabel('Re D(j\omega)'); ylabel('Im D(j\omega)');
    set(gca,'FontName','Arial','FontSize',12);
end
axisFreq = sort([crossW; sqrt(roots([denClosed(1) -denClosed(3) denClosed(5)]))]);
disp('Пересечения кривой Михайлова с осями: частота (рад/с), действительная и мнимая части D');
axisD = polyval(denClosed,1i*axisFreq);
disp([axisFreq real(axisD) imag(axisD)]);
fprintf('Годограф Найквиста пересекает вещественную ось при частоте %.6f рад/с, W = %.6f\n',crossW,crossZ);

t = (0:.01:90).';
hOpen = step(W,t);
hClosed = step(Phi,t);
fStep = figure('Name','Step responses','Color','w','Position',[80 100 900 390]);
subplot(1,2,1); hold on; grid on; box on;
plot([0 32],dcgain(W)*[1 1],'k:','LineWidth',1.1);
plot(t,hOpen,'Color',blue,'LineWidth',1.8);
xlim([0 32]); ylim([-.12 2.65]); xlabel('t, s'); ylabel('h_{W}(t)');
set(gca,'FontName','Arial','FontSize',12);
subplot(1,2,2); hold on; grid on; box on;
plot([0 90],dcgain(Phi)*[1 1],'k:','LineWidth',1.1);
plot(t,hClosed,'Color',orange,'LineWidth',1.6);
xlim([0 90]); xlabel('t, s'); ylabel('h_{\Phi}(t)');
set(gca,'FontName','Arial','FontSize',12);

function drawArrow(pair,color)
    delta = pair(2)-pair(1);
    quiver(real(pair(1)),imag(pair(1)),real(delta),imag(delta),0, ...
        'Color',color,'LineWidth',1.7,'MaxHeadSize',1.8);
end
