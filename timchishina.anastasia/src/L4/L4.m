clc;
clear;
close all;

s = tf('s');
W = 10 / (s^5 + 3*s^4 + 2*s^3 + 2*s^2 + s + 1);
Wz = feedback(W, 1);

disp('Разомкнутая система:');
disp(W);
disp('Замкнутая система:');
disp(Wz);

[~, a] = tfdata(W, 'v');
[~, b] = tfdata(Wz, 'v');

disp('Характеристический полином разомкнутой системы:');
disp(a);
disp('Характеристический полином замкнутой системы:');
disp(b);

Ho = [a(2) a(4) a(6) 0 0;
      a(1) a(3) a(5) 0 0;
      0 a(2) a(4) a(6) 0;
      0 a(1) a(3) a(5) 0;
      0 0 a(2) a(4) a(6)];

Hz = [b(2) b(4) b(6) 0 0;
      b(1) b(3) b(5) 0 0;
      0 b(2) b(4) b(6) 0;
      0 b(1) b(3) b(5) 0;
      0 0 b(2) b(4) b(6)];

disp('Матрица Гурвица разомкнутой системы:');
disp(Ho);
disp('Миноры разомкнутой системы:');
disp([Ho(1,1), det(Ho(1:2,1:2)), det(Ho(1:3,1:3)), det(Ho(1:4,1:4)), det(Ho)]);

disp('Матрица Гурвица замкнутой системы:');
disp(Hz);
disp('Миноры замкнутой системы:');
disp([Hz(1,1), det(Hz(1:2,1:2)), det(Hz(1:3,1:3)), det(Hz(1:4,1:4)), det(Hz)]);

w = [0.0001 0.005:0.005:20];
figure('Color', 'w');
nyquist(W, w);
hold on;
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
grid on;
axis equal;
xlim([-2 15]);
ylim([-8 8]);
title('Годограф Найквиста разомкнутой системы');

figure('Color', 'w');
nyquist(W, w);
hold on;
plot(-1, 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2);
grid on;
axis equal;
xlim([-2 2]);
ylim([-2 2]);
title('Область критической точки');

w = 0:0.005:5;
D = polyval(b, 1i*w);
figure('Color', 'w');
plot(real(D), imag(D), 'b', 'LineWidth', 1.5);
hold on;
plot(real(D(1)), imag(D(1)), 'go', 'MarkerFaceColor', 'g');
xline(0, 'k:');
yline(0, 'k:');
grid on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова замкнутой системы');

figure('Color', 'w');
plot(real(D), imag(D), 'b', 'LineWidth', 1.5);
hold on;
plot(real(D(1)), imag(D(1)), 'go', 'MarkerFaceColor', 'g');
xline(0, 'k:');
yline(0, 'k:');
xlim([10 20]);
ylim([-0.5 5]);
grid on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Начальный участок кривой Михайлова');

disp('Полюса разомкнутой системы:');
disp(pole(W));
disp('Полюса замкнутой системы:');
disp(pole(Wz));

t = 0:0.01:25;
figure('Color', 'w');
step(W, t);
grid on;
title('Переходный процесс разомкнутой системы');
xlabel('Время, с');
ylabel('h(t)');

figure('Color', 'w');
step(Wz, t);
grid on;
title('Переходный процесс замкнутой системы');
xlabel('Время, с');
ylabel('h(t)');
