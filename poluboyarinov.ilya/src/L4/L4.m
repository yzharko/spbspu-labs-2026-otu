clc;
clear;
close all;

s = tf('s');

W = 10 / (2*s^3 + 2*s^2 + s + 1);
Wz = feedback(W, 1);

disp('Полюса разомкнутой системы:');
disp(pole(W));

disp('Полюса замкнутой системы:');
disp(pole(Wz));

a = [2 2 1 1];
b = [2 2 1 11];

Hr = [a(2) a(4) 0;
      a(1) a(3) 0;
      0 a(2) a(4)];

Hz = [b(2) b(4) 0;
      b(1) b(3) 0;
      0 b(2) b(4)];

disp('Матрица Гурвица разомкнутой системы:');
disp(Hr);

disp('Миноры разомкнутой системы:');
disp([Hr(1,1), det(Hr(1:2,1:2)), det(Hr)]);

disp('Матрица Гурвица замкнутой системы:');
disp(Hz);

disp('Миноры замкнутой системы:');
disp([Hz(1,1), det(Hz(1:2,1:2)), det(Hz)]);

figure('Color', 'w');
nyquist(W);
grid on;
hold on;
plot(-1, 0, 'rx', 'MarkerSize', 12, 'LineWidth', 2);
xlabel('Re W(j\omega)');
ylabel('Im W(j\omega)');
title('Годограф Найквиста');

figure('Color', 'w');
nyquist(W);
grid on;
hold on;
plot(-1, 0, 'rx', 'MarkerSize', 12, 'LineWidth', 2);
xlim([-2 0]);
ylim([-2 2]);
axis equal;
xlabel('Re W(j\omega)');
ylabel('Im W(j\omega)');
title('Увеличенный годограф Найквиста');

[~, denZ] = tfdata(Wz, 'v');

w = linspace(0, 20, 3000);
D = polyval(denZ, 1i*w);

D_real = real(D);
D_imag = imag(D);
figure('Color', 'w');

subplot(1, 2, 1);
plot(real(D), imag(D), 'b', 'LineWidth', 2);
hold on;
plot(11, 0, 'go', 'MarkerSize', 8, 'LineWidth', 2);
grid on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Полная кривая Михайлова');

subplot(1, 2, 2);
plot(real(D), imag(D), 'b', 'LineWidth', 2);
hold on;
plot(11, 0, 'go', 'MarkerSize', 8, 'LineWidth', 2);
xlim([10.9 11.1]);
ylim([-0.1 0.1]);
grid on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Начальный участок');

sgtitle('Кривая Михайлова замкнутой системы');

t = linspace(0, 10, 2000);

figure('Color', 'w');
step(W, t);
grid on;
xlabel('Время, с');
ylabel('Выходной сигнал');
title('Разомкнутая система');

figure('Color', 'w');
step(Wz, t);
grid on;
xlabel('Время, с');
ylabel('Выходной сигнал');
title('Замкнутая система');

figure('Color', 'w');
step(W, Wz, t);
grid on;
legend('Разомкнутая', 'Замкнутая', 'Location', 'best');
xlabel('Время, с');
ylabel('Выходной сигнал');
title('Сравнение переходных процессов');
