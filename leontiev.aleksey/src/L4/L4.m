clc;
clear;
close all;

s = tf('s');
W_open = 1 / (0.1*s^3 + 0.1*s^2 + s + 1);
W_closed = feedback(W_open, 1);

D_open = [0.1 0.1 1 1];
D_closed = [0.1 0.1 1 2];

disp('Миноры Гурвица разомкнутой системы:');
disp(hurwitz3(D_open));
disp('Миноры Гурвица замкнутой системы:');
disp(hurwitz3(D_closed));

disp('Полюса разомкнутой системы:');
disp(pole(W_open));
disp('Полюса замкнутой системы:');
disp(pole(W_closed));

w0 = sqrt(10);
w1 = [0 logspace(-6, log10(w0 - 1e-4), 3000)];
w2 = logspace(log10(w0 + 1e-4), 2, 3000);
[Re1, Im1] = nyquist(W_open, w1);
[Re2, Im2] = nyquist(W_open, w2);
Re1 = squeeze(Re1);
Im1 = squeeze(Im1);
Re2 = squeeze(Re2);
Im2 = squeeze(Im2);

figure('Color', 'w');
subplot(1, 2, 1);
plot(Re1, Im1, 'b', 'LineWidth', 1.2);
hold on;
plot(Re1, -Im1, 'b--', 'LineWidth', 1.0);
plot(Re2, Im2, 'b', 'LineWidth', 1.2);
plot(Re2, -Im2, 'b--', 'LineWidth', 1.0);
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
grid on;
box on;
xlim([-5 5]);
ylim([-5 5]);
xlabel('Re W(j\omega)');
ylabel('Im W(j\omega)');
title('Годограф Найквиста');

subplot(1, 2, 2);
plot(Re1, Im1, 'b', 'LineWidth', 1.2);
hold on;
plot(Re1, -Im1, 'b--', 'LineWidth', 1.0);
plot(Re2, Im2, 'b', 'LineWidth', 1.2);
plot(Re2, -Im2, 'b--', 'LineWidth', 1.0);
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
grid on;
box on;
xlim([-2 2]);
ylim([-4 4]);
xlabel('Re W(j\omega)');
ylabel('Im W(j\omega)');
title('Область критической точки');

w = 0:0.01:6;
D = polyval(D_closed, 1i*w);

figure('Color', 'w');
plot(real(D), imag(D), 'b-', 'LineWidth', 1.8);
hold on;
plot(real(D(1)), imag(D(1)), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(1, 0, 'mo', 'MarkerFaceColor', 'm', 'MarkerSize', 8);
plot(0, -sqrt(20), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
text(2.15, 0.45, '\omega = 0');
text(1.15, 0.85, '\omega = \surd10');
text(0.15, -5.2, '\omega = \surd20');
xline(0, 'k:');
yline(0, 'k:');
xlim([-3 3]);
ylim([-18 3]);
grid on;
box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова');

t1 = 0:0.01:20;
t2 = 0:0.01:10;

figure('Color', 'w');
subplot(2, 1, 1);
step(W_open, t1);
grid on;
title('Переходный процесс разомкнутой системы');
xlabel('t, c');
ylabel('y(t)');

subplot(2, 1, 2);
step(W_closed, t2);
grid on;
title('Переходный процесс замкнутой системы');
xlabel('t, c');
ylabel('y(t)');

function d = hurwitz3(a)
    H = [a(2) a(4) 0; a(1) a(3) 0; 0 a(2) a(4)];
    d = [H(1, 1), det(H(1:2, 1:2)), det(H)];
end

