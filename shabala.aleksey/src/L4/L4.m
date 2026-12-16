clc;
clear;
close all;

ink = [0.12 0.16 0.21];
blue = [0.08 0.34 0.65];
red = [0.72 0.16 0.22];
green = [0.12 0.46 0.30];
gray = [0.40 0.44 0.50];
figure_style = {'Theme', 'light', 'Color', 'w', 'Position', [100 100 840 580], ...
    'DefaultAxesColor', 'w', 'DefaultAxesFontName', 'Arial', ...
    'DefaultAxesFontSize', 13, 'DefaultAxesXColor', ink, 'DefaultAxesYColor', ink, ...
    'DefaultAxesGridColor', [0.78 0.81 0.85], 'DefaultAxesGridAlpha', 0.70, ...
    'DefaultTextFontName', 'Arial', 'DefaultTextFontSize', 13, 'DefaultTextColor', ink, ...
    'DefaultTextInterpreter', 'none', ...
    'DefaultLegendColor', 'w', 'DefaultLegendTextColor', ink, 'DefaultLegendFontSize', 12};

s = tf('s');
W_open = 10 / (2*s^3 + 2*s^2 + s + 1);
W_closed = feedback(W_open, 1);
[~, D_open] = tfdata(W_open, 'v')
[~, D_closed] = tfdata(W_closed, 'v')

D = [D_open; D_closed];
delta1 = D(:, 2);
delta2 = D(:, 2).*D(:, 3) - D(:, 1).*D(:, 4);
delta3 = D(:, 4).*delta2;
hurwitz_minors = [delta1, delta2, delta3]

w0 = 1/sqrt(2);
radius = 0.1;
w_max = 100;
w_low = linspace(1e-4, w0 - radius, 501);
w_high = logspace(log10(w0 + radius), log10(w_max), 1001);

[re_low, im_low] = nyquist(W_open, w_low);
[re_high, im_high] = nyquist(W_open, w_high);
W_low = [dcgain(W_open); reshape(re_low + 1i*im_low, [], 1)];
W_high = reshape(re_high + 1i*im_high, [], 1);

s_bypass = 1i*w0 + radius*exp(1i*linspace(-pi/2, pi/2, 721).');
s_outer = w_max*exp(1i*linspace(pi/2, -pi/2, 721).');
W_bypass = 10 ./ polyval(D_open, s_bypass);
W_outer = 10 ./ polyval(D_open, s_outer);

W_pos = [W_low; W_bypass(2:end-1); W_high];
W_contour = [conj(flipud(W_pos)); W_pos(2:end); W_outer(2:end)];
phase = unwrap(angle(1 + W_contour));
turns = round((phase(end) - phase(1)) / (2*pi))

W_axis = [W_low; NaN; W_high; NaN; conj(W_low); NaN; conj(W_high)];
W_arcs = [W_bypass; NaN; conj(W_bypass); NaN; W_outer];
titles = {'Годограф Найквиста разомкнутой системы', ...
          'Область критической точки'};

for k = 1:2
    figure(figure_style{:});
    plot(real(W_axis), imag(W_axis), '-', 'Color', blue, 'LineWidth', 2);
    hold on;
    plot(real(W_arcs), imag(W_arcs), '--', 'Color', gray, 'LineWidth', 1.6);
    plot(-1, 0, '+', 'Color', red, 'MarkerSize', 12, 'LineWidth', 2);
    grid on;
    axis equal;
    xlabel('Re W(jω)');
    ylabel('Im W(jω)');
    title(titles{k});
    if k == 1
        legend('Вдоль мнимой оси', 'Дуги контура', 'Точка (-1, 0)', ...
               'Location', 'best');
    else
        xlim([-3 2]);
        ylim([-2 2]);
    end
end

w = 0:0.005:3;
Djw = polyval(D_closed, 1i*w);

figure(figure_style{:});
plot(real(Djw), imag(Djw), '-', 'Color', blue, 'LineWidth', 2);
hold on;
plot(real(Djw(1)), imag(Djw(1)), 'o', 'Color', green, 'MarkerFaceColor', green);
plot(real(Djw(end)), imag(Djw(end)), 's', 'Color', red, 'MarkerFaceColor', red);
text(real(Djw(1)) - 0.25, imag(Djw(1)) + 1.2, 'ω = 0', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(real(Djw(end)) + 0.25, imag(Djw(end)) - 0.6, 'ω = 3', ...
     'VerticalAlignment', 'top');
xline(0, ':', 'Color', gray);
yline(0, ':', 'Color', gray);
grid on;
box on;
xlabel('Re D(jω)');
ylabel('Im D(jω)');
title('Кривая Михайлова D(jω)');

poles_open = pole(W_open)
poles_closed = pole(W_closed)

t = 0:0.02:20;
[y_open, t_open] = step(W_open, t);
[y_closed, t_closed] = step(W_closed, t);

figure(figure_style{:});
tiledlayout(2, 1);
nexttile;
plot(t_open, y_open, '-', 'Color', blue, 'LineWidth', 2);
grid on;
ylabel('y(t)');
title('Разомкнутая система');

ax_closed = nexttile;
plot(ax_closed, t_closed, y_closed, '-', 'Color', red, 'LineWidth', 2);
ax_closed.YAxis.Exponent = 0;
grid on;
xlabel('Время, с');
ylabel('y(t)');
title('Замкнутая система');
