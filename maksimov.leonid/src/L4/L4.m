clc;
clear;
close all;

s = tf('s');
W_open   = 3 / (0.1*s^3 + 0.01*s^2 + 0.1*s + 1);
W_closed = feedback(W_open, 1);

[~, den_o] = tfdata(W_open, 'v');
[~, den_c] = tfdata(W_closed, 'v');
den_o = round(den_o, 10);
den_c = round(den_c, 10);

disp('Характеристический полином разомкнутой системы:'); disp(den_o);
disp('Характеристический полином замкнутой системы:');   disp(den_c);
disp('Полюса разомкнутой системы:'); disp(pole(W_open));
disp('Полюса замкнутой системы:');   disp(pole(W_closed));

q = den_o / den_o(1);
p = den_c / den_c(1);

minor_o = q(2)*q(3) - q(4);
minor_c = p(2)*p(3) - p(4);

fprintf('\nКритерий Гурвица, разомкнутая система: a2*a1 - a0 = %.4f\n', minor_o);
if all(q > 0) && minor_o > 0
    disp('  -> разомкнутая система устойчива');
else
    disp('  -> разомкнутая система неустойчива');
end

fprintf('Критерий Гурвица, замкнутая система:    a2*a1 - a0 = %.4f\n', minor_c);
if all(p > 0) && minor_c > 0
    disp('  -> замкнутая система устойчива');
else
    disp('  -> замкнутая система неустойчива');
end

figure('Color', 'w');
nyquist(W_open);
grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
title('Годограф Найквиста разомкнутой системы W(s)');

figure('Color', 'w');
nyquist(W_open); grid on; hold on;
plot(-1, 0, 'r+', 'MarkerSize', 14, 'LineWidth', 2);
xlim([-3 2]); ylim([-2 2]);
title('Область критической точки');

w = 0:0.01:30;
Djw = polyval(den_c, 1i*w);

figure('Color', 'w');
plot(real(Djw), imag(Djw), 'b-', 'LineWidth', 1.8); hold on;
plot(real(Djw(1)), imag(Djw(1)), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(real(Djw(end)), imag(Djw(end)), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
text(real(Djw(1)),   imag(Djw(1)),   '  \omega = 0',  'Color', 'g');
text(real(Djw(end)), imag(Djw(end)), '  \omega = 30', 'Color', 'r');
plot([0 0], [min(imag(Djw)) max(imag(Djw))], 'k:', 'LineWidth', 0.8);
plot([min(real(Djw)) max(real(Djw))], [0 0], 'k:', 'LineWidth', 0.8);
grid on; box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова D(j\omega), полный вид');

wz = 0:0.0005:1.2;
Dz = polyval(den_c, 1i*wz);
D1 = polyval(den_c, 1i*1);

figure('Color', 'w');
plot(real(Dz), imag(Dz), 'b-', 'LineWidth', 1.8); hold on;
plot(real(Dz(1)), imag(Dz(1)), 'go', 'MarkerFaceColor', 'g', 'MarkerSize', 8);
plot(real(D1), imag(D1), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
text(real(Dz(1)), imag(Dz(1)), '  \omega = 0', 'Color', 'g');
text(real(D1), imag(D1), '  \omega = 1', 'Color', 'r');
xlim([3.99 4.005]); ylim([-0.005 0.045]);
plot(xlim, [0 0], 'k:', 'LineWidth', 0.8);
grid on; box on;
xlabel('Re D(j\omega)');
ylabel('Im D(j\omega)');
title('Кривая Михайлова: начало кривой (ω от 0 до 1)');

t = 0:0.02:10;

figure('Color', 'w');
subplot(2,1,1);
step(W_open, t); grid on;
title('Переходный процесс разомкнутой системы (ступенчатое воздействие)');

subplot(2,1,2);
step(W_closed, t); grid on;
title('Переходный процесс замкнутой системы (ступенчатое воздействие)');
