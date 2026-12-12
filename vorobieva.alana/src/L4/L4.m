clc;
clear;
close all;

s = tf('s');

W_open   = 100 / (5*s^4 + 0.1*s^3 + 2*s^2 + 2*s + 1);
W_closed = feedback(W_open, 1);

disp('Разомкнутая система W(s):');   W_open
disp('Замкнутая система W_зам(s):'); W_closed

a0=5; a1=0.1; a2=2; a3=2; a4_open=1;

H_open = [a1, a3, 0, 0;
          a0, a2, a4_open, 0;
          0,  a1, a3, 0;
          0,  a0, a2, a4_open];

D1_open = det(H_open(1:1,1:1));
D2_open = det(H_open(1:2,1:2));
D3_open = det(H_open(1:3,1:3));
D4_open = det(H_open(1:4,1:4));

disp('Гурвиц (разомкнутая):');
disp(['D1=', num2str(D1_open), ' D2=', num2str(D2_open), ...
      ' D3=', num2str(D3_open), ' D4=', num2str(D4_open)]);
if D1_open>0 && D2_open>0 && D3_open>0 && D4_open>0
    disp('Разомкнутая система устойчива');
else
    disp('Разомкнутая система неустойчива');
end

a4_closed = 101;
H_closed = [a1, a3, 0, 0;
            a0, a2, a4_closed, 0;
            0,  a1, a3, 0;
            0,  a0, a2, a4_closed];

D1_closed = det(H_closed(1:1,1:1));
D2_closed = det(H_closed(1:2,1:2));
D3_closed = det(H_closed(1:3,1:3));
D4_closed = det(H_closed(1:4,1:4));

disp('Гурвиц (замкнутая):');
disp(['D1=', num2str(D1_closed), ' D2=', num2str(D2_closed), ...
      ' D3=', num2str(D3_closed), ' D4=', num2str(D4_closed)]);
if D1_closed>0 && D2_closed>0 && D3_closed>0 && D4_closed>0
    disp('Замкнутая система устойчива');
else
    disp('Замкнутая система неустойчива');
end

disp('Корни разомкнутой системы:');
disp(roots([5, 0.1, 2, 2, 1]));
disp('Корни замкнутой системы:');
disp(roots([5, 0.1, 2, 2, 101]));

figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы');

figure('Color', 'w');
nyquist(W_open); grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-3 2]); ylim([-2 2]);
title('Область критической точки (-1, j0)');

[num, den] = tfdata(W_closed, 'v');
D = round(den, 10);
w = 0:0.001:10;
Djw = polyval(D, 1i*w);

scale = max(abs(Djw));
Re_norm = real(Djw) / scale;
Im_norm = imag(Djw) / scale;

figure('Color', 'w');
plot(Re_norm, Im_norm, 'b-', 'LineWidth', 1.8); hold on;
plot(Re_norm(1), Im_norm(1), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(Re_norm(end), Im_norm(end), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
text(Re_norm(1), Im_norm(1), '  \omega = 0', 'Color', 'g');
text(Re_norm(end), Im_norm(end), '  \omega = max', 'Color', 'r');
plot([0 0], [min(Im_norm) max(Im_norm)], 'k:', 'LineWidth', 0.8);
plot([min(Re_norm) max(Re_norm)], [0 0], 'k:', 'LineWidth', 0.8);
grid on; box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова (нормированная)');
axis equal;

t = 0:0.01:5;
figure('Color', 'w');
step(W_open, t); hold on;
step(W_closed, t);
grid on;
legend('Разомкнутая', 'Замкнутая');
title('Переходные процессы при ступенчатом воздействии');
xlabel('Время, с');
ylabel('y(t)');

figs = findall(0, 'Type', 'figure');
for i = 1:numel(figs)
    exportgraphics(figs(i), sprintf('fig_%d.png', figs(i).Number), 'Resolution', 300);
end
