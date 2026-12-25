clear; clc; close all

D_open = [2 2 1 1];
D_closed = [2 2 1 11];
W_open = tf(10, D_open);
W_closed = feedback(W_open, 1);

disp('Полюса разомкнутой системы');
disp(roots(D_open));
disp('Полюса замкнутой системы');
disp(roots(D_closed));

H_open = [2 1 0; 2 1 0; 0 2 1];
H_closed = [2 11 0; 2 1 0; 0 2 11];
minors = zeros(2, 3);
for n = 1:3
    minors(1,n) = det(H_open(1:n,1:n));
    minors(2,n) = det(H_closed(1:n,1:n));
end
fprintf('Миноры Гурвица, разомкнутая: %g, %g, %g\n', minors(1,:));
fprintf('Миноры Гурвица, замкнутая: %g, %g, %g\n', minors(2,:));

pole_frequency = 1/sqrt(2);
epsilon = 0.02;
R = 60;
below = linspace(0, pole_frequency-epsilon, 600);
above = logspace(log10(pole_frequency+epsilon), log10(R), 1000);

figure('Name', 'ЛР №4. Годограф Найквиста', 'Color', 'w');
subplot(1, 2, 1);
hold on; grid on; axis equal
for w = {below(2:end), above}
    [re, im] = nyquist(W_open, w{1});
    plot(squeeze(re), squeeze(im), 'b-', squeeze(re), -squeeze(im), 'b--');
end
plot(-1, 0, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
xlim([-8 14]); ylim([-15 15]);
title('Найквист, ветви j\omega');
xlabel('Re W'); ylabel('Im W');

theta = linspace(-pi/2, pi/2, 500);
contour = [
    1i*linspace(-R, -pole_frequency-epsilon, 4000), ...
    -1i*pole_frequency + epsilon*exp(1i*theta), ...
    1i*linspace(-pole_frequency+epsilon, pole_frequency-epsilon, 1500), ...
    1i*pole_frequency + epsilon*exp(1i*theta), ...
    1i*linspace(pole_frequency+epsilon, R, 4000), ...
    R*exp(-1i*theta)];
mapped = 10./polyval(D_open, contour);
phase = unwrap(angle(1 + mapped));
turns = (phase(end) - phase(1))/(2*pi);
fprintf('Обходы точки −1 против часовой стрелки: %.0f\n', turns);
assert(round(turns) == -2, 'Проверьте контур Найквиста.');

subplot(1, 2, 2);
hold on; grid on; axis equal
plot(real(mapped), imag(mapped), 'b-', 'LineWidth', 1.2);
plot(-1, 0, 'rx', 'MarkerSize', 10, 'LineWidth', 2);
title('Контур с обходом полюсов');
xlabel('Re W'); ylabel('Im W');

omega = linspace(0, R, 3001);
curve = polyval(D_closed, 1i*omega);
mikhailov_phase = unwrap(angle(curve));
fprintf('Приращение аргумента Михайлова при omega = %g: %.2f градуса\n', ...
    R, (mikhailov_phase(end) - mikhailov_phase(1))*180/pi);

figure('Name', 'ЛР №4. Кривая Михайлова', 'Color', 'w');
subplot(1, 2, 1);
zoom = omega <= 3;
plot(real(curve(zoom)), imag(curve(zoom)), 'b-', 0, 0, 'rx');
grid on; title('Кривая, 0–3 рад/с');
xlabel('Re D'); ylabel('Im D');

subplot(1, 2, 2);
plot(omega, mikhailov_phase*180/pi, 'b-', 'LineWidth', 1.2);
grid on; title('Изменение аргумента');
xlabel('\omega, рад/с'); ylabel('Аргумент, градусы');

time_open = 0:0.01:30;
time_closed = 0:0.01:12;
figure('Name', 'ЛР №4. Переходные процессы', 'Color', 'w');
subplot(2, 1, 1);
step(W_open, time_open); grid on
title('Разомкнутая система: незатухающие колебания');

subplot(2, 1, 2);
step(W_closed, time_closed); grid on
title('Замкнутая система: расходящиеся колебания');
