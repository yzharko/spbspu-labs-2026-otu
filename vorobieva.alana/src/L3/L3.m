clc; clear; close all;

s = tf('s');

K0 = 3.8;
T0 = 1.1;
T1 = 1.5;
T2 = 1.6;
T1a = 2*T2;
K_values = [0.5 1 2 5 10];
T_values = [0.1 0.5 1 2 5];

w = logspace(-2, 2, 1000);

names = {
  'Интегрирующее', 'Дифференцирующее', 'Усилительное', ...
  'Апериодическое 1-го порядка', 'Апериодическое 2-го порядка', 'Колебательное', ...
  'Консервативное', 'Инерционное интегрирующее', 'Реальное дифференцирующее', ...
  'Форсирующее', 'Изодромное'
  };

W = {
  @(K,T) K/s
  @(K,T) K*s
  @(K,T) tf(K)
  @(K,T) K/(T*s + 1)
  @(K,T) K/(T2^2*s^2 + T1a*s + 1)
  @(K,T) K/(T2^2*s^2 + T1*s + 1)
  @(K,T) K/(T*s^2 + 1)
  @(K,T) K/(s*(T*s + 1))
  @(K,T) K*s/(T*s + 1)
  @(K,T) K*(T*s + 1)
  @(K,T) K*(T*s + 1)/s
};

all_links = 1:11;
T_links = [4 7 8 9 10 11];

nyquist_window(all_links, W, names, K0, T0, w);

bode_window(all_links, W, names, K0, T0, {}, w);

labelsK = arrayfun(@(k) sprintf('K = %.2g', k), K_values, 'UniformOutput', false);
bode_window(all_links, W, names, K_values, T0*ones(size(K_values)), labelsK, w);

labelsT = arrayfun(@(t) sprintf('T = %.2g', t), T_values, 'UniformOutput', false);
bode_window(T_links, W, names, K0*ones(size(T_values)), T_values, labelsT, w);

fprintf('Сопрягающие частоты w_c = 1/T:\n');
for i = 1:length(T_values)
    fprintf('T = %.2f c, omega_c = %.3f рад/с\n', T_values(i), 1/T_values(i));
end

fprintf('\nУровень ЛАЧХ при низких частотах 20*lg(K):\n');
for i = 1:length(K_values)
    fprintf('K = %.2f, L = %.2f дБ\n', K_values(i), 20*log10(K_values(i)));
end

drawnow;
figs = findall(0, 'Type', 'figure');
for i = 1:numel(figs)
    exportgraphics(figs(i), sprintf('fig_%d.png', figs(i).Number), 'Resolution', 300);
end

function nyquist_window(idxs, W, names, K, T, w)
m = length(idxs);
nc = ceil(sqrt(m));
nr = ceil(m/nc);
lim = 1.6*K;
figure('Color', 'w', 'Position', [50 50 1400 900]);
t = tiledlayout(nr, nc, 'TileSpacing', 'loose');
for k = 1:m
  n = idxs(k);
  ax = nexttile(t);  hold(ax, 'on');  grid(ax, 'on');

  H = squeeze(freqresp(W{n}(K, T), w));
  plot(ax, real(H),  imag(H), 'b-');
  plot(ax, real(H), -imag(H), 'b--');
  plot(ax, real(H(1)), imag(H(1)), 'bo', 'MarkerFaceColor', 'b');
  plot(ax, -1, 0, 'r+', 'MarkerSize', 8, 'LineWidth', 1.5);

  xlim(ax, [-lim lim]);
  ylim(ax, [-lim lim]);
  title(ax, names{n});
  xlabel(ax, 'Re');
  ylabel(ax, 'Im');
end
end

function bode_window(idxs, W, names, K, T, labels, w)
m = length(idxs);
nc = ceil(sqrt(m));
nr = ceil(m/nc);
figure('Color', 'w', 'Position', [50 50 1400 900]);
outer = tiledlayout(nr, nc, 'TileSpacing', 'loose');

for k = 1:m
  n = idxs(k);
  inner = tiledlayout(outer, 2, 1, 'TileSpacing', 'compact');
  inner.Layout.Tile = k;

  ax1 = nexttile(inner);  hold(ax1, 'on');  grid(ax1, 'on');
  ax2 = nexttile(inner);  hold(ax2, 'on');  grid(ax2, 'on');

  for j = 1:length(K)
      [mag, ph] = bode(W{n}(K(j), T(j)), w);
      semilogx(ax1, w, 20*log10(squeeze(mag)));
      semilogx(ax2, w, squeeze(ph));
  end
  set([ax1 ax2], 'XScale', 'log');
  xlim(ax1, [w(1) w(end)]);
  xlim(ax2, [w(1) w(end)]);
  title(ax1, names{n});
  ylabel(ax1, 'L, дБ');
  ylabel(ax2, '\psi, град');
  xlabel(ax2, '\omega, рад/с');

  if ~isempty(labels)
      legend(ax1, labels, 'Location', 'best');
  end
end
end
