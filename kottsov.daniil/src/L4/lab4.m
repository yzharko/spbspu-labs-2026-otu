clc; clear; close all;

s = tf('s');
W_open = 2 / (s^4 + 5*s^3 + 5*s^2 + 3*s + 1);
W_closed = feedback(W_open, 1);

fig1 = figure('Color', 'w');
[re,im] = nyquist(W_open);
re = squeeze(re);
im = squeeze(im);
grid on;
hold on;
plot(re, im, 'r');
plot(re, - im, 'g');
plot(-1, 0, 'go','MarkerFaceColor', 'b');
title('Годограф Найквиста открытой системы');
xlabel('Re');
ylabel('Im');
hold off;
saveas(fig1, 'найквист_откр.png');

[C, D] = tfdata(W_closed, 'v');
omega = linspace(0,3,30000);
D_omega = polyval(D, 1i*omega);

fig2 = figure('Color', 'w');
grid on;
hold on;
plot(real(D_omega), imag(D_omega), 'r');
plot(real(D_omega(1)), imag(D_omega(1)), 'go','MarkerFaceColor', 'g');
plot(real(D_omega(end)), imag(D_omega(end)), 'rs','MarkerFaceColor', 'b');
xline(0,'w-');
yline(0,'w-');
title('Годограф Михайлова закрытой системы');
xlabel('Re');
ylabel('Im');
hold off;
saveas(fig2, 'мих_закр.png');

time =  linspace(0,120,12000);

fig3 = figure('Color', 'w');
h_op = step(W_open, time);
h_cl = step(W_closed, time);
subplot(1,2,1);
grid on;
hold on;
plot(time, h_op,'g');
title('Реакция открытой системы на ступенчатое воздействие');
xlabel('t(s)');
ylabel('A');
hold off;
subplot(1,2,2);
grid on;
hold on;
plot(time, h_cl,'r');
title('Реакция закрытой системы на ступенчатое воздействие');
xlabel('t(s)');
ylabel('A');
hold off;
saveas(fig3, 'ступ_реакция.png');

disp('Полюса закрытой системы:');
disp(pole(W_closed));
disp('Комплексные сопряжённые полюса имеют положительную дейст. часть');
disp('Полюса открытой системы:');
disp(pole(W_open));
disp('Все полюса имеют отрицательную дейст. часть');
