clear; clc; close all;

K = 10;
aDen = [1 3 2 2 1 1];
nOrd = numel(aDen) - 1;
tol = 1e-8;
base = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(base, 'materials', 'figs');
resdir = fullfile(base, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

cOpen = [0 0.44 0.48]; cClosed = [0.85 0.45 0.10];
cAux = [0.38 0.70 0.72]; cCrit = [0.30 0.30 0.34];

sys(1).key = 'open'; sys(1).title = 'Разомкнутая система'; sys(1).W = tf(K, aDen);
sys(2).key = 'closed'; sys(2).title = 'Замкнутая система';
sys(2).W = feedback(sys(1).W, 1);

for k = 1:2
    [~, a] = tfdata(sys(k).W, 'v');
    p = roots(a);
    [~, ord] = sortrows([real(p), -imag(p)]);
    [H, d] = minor_chain(a);
    sys(k).a = a(:).'; sys(k).p = p(ord); sys(k).H = H; sys(k).d = d;
    sys(k).stable = double(a(1) > 0 && all(d > 0));
    sys(k).rhp = sum(real(sys(k).p) > tol);
end

wNy = [0, logspace(-2, 3, 4000)].';
hNy = squeeze(freqresp(sys(1).W, wNy));
sys(1).w = wNy; sys(1).h = hNy;
dist = abs(hNy + 1);
minDist = min(dist);
kMin = find(dist <= minDist*(1 + 1e-3), 1, 'first');
omegaStar = wNy(kMin);
P = sys(1).rhp;
phiNy = unwrap(angle(hNy + 1));
N = round(-(phiNy(end) - phiNy(1))/pi);
Z = P + N;
nAxis = sum(abs(real(sys(1).p)) < tol);

wMax = 200;
wM = linspace(0, wMax, 20001);
hM = polyval(sys(2).a, 1i*wM);
argM = unwrap(angle(hM));
argPi = (argM(end) - argM(1))/pi;
throughOrigin = double(min(abs(hM)) < 1e-9);
sys(2).w = wM; sys(2).h = hM;

for k = 1:2
    [~, kd] = max(real(sys(k).p));
    sig = max(real(sys(k).p(kd)), tol);
    wd = abs(imag(sys(k).p(kd)));
    if wd > tol, tPer = 2*pi/wd; else, tPer = 0; end
    tEnd = min(30, max([5, 3.5/sig, tPer]));
    tt = linspace(0, tEnd, 3000).';
    yy = step(sys(k).W, tt); yy = yy(:);
    sys(k).t = tt; sys(k).y = yy; sys(k).tEnd = tEnd;
    sys(k).yEnd = yy(end); sys(k).maxAbs = max(abs(yy));
    sys(k).dc = dcgain(sys(k).W);
    sys(k).diverges = double(any(real(sys(k).p) > tol));
    sys(k).oscillates = double(~sys(k).diverges && ...
        max(abs(real(sys(k).p))) < tol && any(abs(imag(sys(k).p)) > tol));
end

f = new_fig(13.5, 10.5); new_ax(f);
hO = sys(1).h; wO = sys(1).w;
h1 = plot(real(hO), imag(hO), 'Color', cOpen, 'LineWidth', 1.8);
h2 = plot(real(hO), -imag(hO), '--', 'Color', cAux, 'LineWidth', 1.2);
yline(0, 'Color', cCrit, 'LineWidth', 0.6);
xline(0, 'Color', cCrit, 'LineWidth', 0.6);
plot(-1, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', cCrit, ...
    'MarkerEdgeColor', cCrit);
text(-1.15, 0.75, '(-1; 0)', 'Color', cCrit, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right');
ka = find(wO >= 0.45, 1, 'first');
kb = min(ka + 60, numel(hO));
dv = (hO(kb) - hO(ka))/abs(hO(kb) - hO(ka));
quiver(real(hO(ka)), imag(hO(ka)), real(dv)*1.4, imag(dv)*1.4, 0, ...
    'Color', cOpen, 'LineWidth', 1.3, 'MaxHeadSize', 2.5);
text(real(hO(ka))-1.9, imag(hO(ka))-0.55, 'ω растёт', ...
    'Color', cOpen, 'Interpreter', 'none');
xlabel('Re W(j\omega)'); ylabel('Im W(j\omega)');
axis equal;
xlim([min([real(hO); -1])-0.9, max(real(hO))+0.9]);
ylim([min(imag(hO))-0.9, max(-imag(hO))+0.9]);
lg = legend([h1 h2], {'ω ≥ 0', 'ω ≤ 0 (зеркальная ветвь)'}, ...
    'Location', 'southwest', 'Interpreter', 'none');
set(lg, 'Box', 'off');
export_png(f, 'fig01_nyquist_full.png', figdir);

f = new_fig(11.5, 11); new_ax(f);
sel = abs(hO + 1) <= minDist + 0.45;
th = linspace(0, 2*pi, 600);
h1 = plot(real(hO(sel)), imag(hO(sel)), 'Color', cOpen, 'LineWidth', 1.9);
h2 = plot(-1, 0, 'o', 'MarkerSize', 7.5, 'MarkerFaceColor', cCrit, ...
    'MarkerEdgeColor', cCrit);
h3 = plot(-1 + minDist*cos(th), minDist*sin(th), ':', 'Color', cAux, ...
    'LineWidth', 1.4);
yline(0, 'Color', cCrit, 'LineWidth', 0.6);
xline(0, 'Color', cCrit, 'LineWidth', 0.6);
text(-1, 0.18, '(-1; 0)', 'Color', cCrit, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center');
text(-0.05, -minDist-0.05, sprintf('r = %.3g', minDist), 'Color', cAux, ...
    'HorizontalAlignment', 'right');
xlabel('Re W(j\omega)'); ylabel('Im W(j\omega)');
axis equal;
xlim([-1-minDist-0.18, 0.18]);
ylim([-minDist-0.18, minDist+0.18]);
lg = legend([h1 h2 h3], {'годограф, ω ≥ 0', 'критическая точка', ...
    'окружность радиуса r'}, 'Location', 'southoutside', 'Interpreter', 'none');
set(lg, 'Box', 'off');
export_png(f, 'fig02_nyquist_zoom.png', figdir);

f = new_fig(11.5, 12.5); new_ax(f);
hMv = sys(2).h;
h1 = plot(real(hMv), imag(hMv), 'Color', cClosed, 'LineWidth', 1.5);
yline(0, 'Color', cCrit, 'LineWidth', 0.6);
xline(0, 'Color', cCrit, 'LineWidth', 0.6);
kVis = find(abs(hMv) <= 1e3, 1, 'last');
Rvis = 1.05*max(abs(hMv(1:kVis)));
plot(real(hMv(1)), imag(hMv(1)), 'o', 'MarkerSize', 7.5, ...
    'MarkerFaceColor', cClosed, 'MarkerEdgeColor', cClosed);
plot(real(hMv(kVis)), imag(hMv(kVis)), '^', 'MarkerSize', 7, ...
    'MarkerFaceColor', 'w', 'MarkerEdgeColor', cClosed, 'LineWidth', 1.2);
text(real(hMv(kVis))*0.78, imag(hMv(kVis))*1.02, ...
    '\omega \rightarrow \omega_{max}', 'Color', cClosed);
text(real(hMv(1))*1.02, -0.09*Rvis, '\omega = 0', 'Color', cClosed);
xlabel('Re D_c(j\omega)'); ylabel('Im D_c(j\omega)');
axis equal;
xlim([-0.08*Rvis, Rvis]); ylim([-0.12*Rvis, 1.05*Rvis]);
export_png(f, 'fig03_mikhailov_full.png', figdir);

f = new_fig(12.5, 9); new_ax(f);
k4 = find(sys(2).w <= 1.6, 1, 'last');
hv = hMv(1:k4);
plot(real(hv), imag(hv), 'Color', cClosed, 'LineWidth', 2.0);
yline(0, 'Color', cCrit, 'LineWidth', 0.7);
seg = find(sys(2).w >= 0.4 & sys(2).w <= 1.6);
[~, jm] = min(abs(imag(hMv(seg))));
kt = seg(jm);
plot(real(hMv(1)), imag(hMv(1)), 'o', 'MarkerSize', 7.5, ...
    'MarkerFaceColor', cClosed, 'MarkerEdgeColor', cClosed);
plot(real(hMv(kt)), imag(hMv(kt)), 'd', 'MarkerSize', 8, ...
    'MarkerFaceColor', cCrit, 'MarkerEdgeColor', cCrit);
text(real(hMv(kt))+0.25, imag(hMv(kt))+0.16, ...
    sprintf('\\omega = %.3g', sys(2).w(kt)), 'Color', cCrit);
text(real(hMv(1))+0.2, -0.10*max(imag(hv)), '\omega = 0', ...
    'Color', cClosed, 'HorizontalAlignment', 'left');
xlabel('Re D_c(j\omega)'); ylabel('Im D_c(j\omega)');
xlim([min(real(hv))-0.8, max(real(hv))+0.8]);
ylim([-0.6, max(imag(hv))+0.3]);
export_png(f, 'fig04_mikhailov_zoom.png', figdir);

f = new_fig(16.5, 8);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
cols = [cOpen; cClosed];
for k = 1:2
    ax = nexttile(tl);
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    set(ax, 'FontName', 'Liberation Serif', 'FontSize', 9, ...
        'GridAlpha', 0.22, 'TickDir', 'out', 'LineWidth', 0.7);
    plot(ax, sys(k).t, sys(k).y, 'Color', cols(k,:), 'LineWidth', 1.7);
    yl = [min(sys(k).y), max(sys(k).y)];
    pad = max(0.08*diff(yl), 0.5);
    ylim([yl(1)-pad, yl(2)+pad]);
    xlim([0, sys(k).tEnd]);
    xlabel('t, с'); ylabel('y(t), отн. ед.');
    title(sys(k).title, 'FontWeight', 'normal', 'FontSize', 10);
end
export_png(f, 'fig05_step.png', figdir);

f = new_fig(15.5, 8); new_ax(f);
h1 = plot(sys(1).t, sys(1).y, 'Color', cOpen, 'LineWidth', 1.8);
h2 = plot(sys(2).t, sys(2).y, 'Color', cClosed, 'LineWidth', 1.8);
yline(0, 'Color', cCrit, 'LineWidth', 0.6);
yy0 = [min(sys(1).y), max(sys(1).y)];
yy1 = [min(sys(2).y), max(sys(2).y)];
yl = [min(yy0(1), yy1(1)), max(yy0(2), yy1(2))];
pad = 0.08*diff(yl);
ylim([yl(1)-pad, yl(2)+pad]);
xlim([0, max(sys(1).tEnd, sys(2).tEnd)]);
xlabel('t, с'); ylabel('y(t), отн. ед.');
lg = legend([h1 h2], {'разомкнутая', 'замкнутая'}, 'Location', 'northwest');
set(lg, 'Box', 'off');
export_png(f, 'fig06_step_compare.png', figdir);

fid = fopen(fullfile(resdir, 'hurwitz.csv'), 'w');
fprintf(fid, 'system,order,a0,a1,a2,a3,a4,a5,d1,d2,d3,d4,d5,stable,rhp\n');
for k = 1:2
    av = [sys(k).a, nan(1, 6-numel(sys(k).a))];
    dv = [sys(k).d, nan(1, 5-numel(sys(k).d))];
    fprintf(fid, '%s,%d,', sys(k).key, nOrd);
    fprintf(fid, '%.6g,', av(1:end-1)); fprintf(fid, '%.6g,', av(end));
    fprintf(fid, '%.6g,', dv(1:end-1)); fprintf(fid, '%.6g,', dv(end));
    fprintf(fid, '%d,%d\n', sys(k).stable, sys(k).rhp);
end
fclose(fid);

fid = fopen(fullfile(resdir, 'roots.csv'), 'w');
fprintf(fid, 'system,index,re,im\n');
for k = 1:2
    for i = 1:numel(sys(k).p)
        fprintf(fid, '%s,%d,%.6f,%.6f\n', sys(k).key, i, ...
            real(sys(k).p(i)), imag(sys(k).p(i)));
    end
end
fclose(fid);

fid = fopen(fullfile(resdir, 'nyquist.csv'), 'w');
fprintf(fid, 'system,P,N,Z,poles_on_axis,omega_star,min_dist\n');
fprintf(fid, 'open,%d,%d,%d,%d,%.6g,%.6g\n', P, N, Z, nAxis, omegaStar, minDist);
fclose(fid);

fid = fopen(fullfile(resdir, 'mikhailov.csv'), 'w');
fprintf(fid, 'system,order,arg_pi,rhp,stable,through_origin\n');
fprintf(fid, 'closed,%d,%.6g,%d,%d,%d\n', nOrd, argPi, sys(2).rhp, ...
    sys(2).stable, throughOrigin);
fclose(fid);

fid = fopen(fullfile(resdir, 'step.csv'), 'w');
fprintf(fid, 'system,dc_gain,y_end,max_abs,diverges,oscillates,t_end\n');
for k = 1:2
    fprintf(fid, '%s,%.6g,%.6g,%.6g,%d,%d,%.6g\n', sys(k).key, sys(k).dc, ...
        sys(k).yEnd, sys(k).maxAbs, sys(k).diverges, sys(k).oscillates, sys(k).tEnd);
end
fclose(fid);

function f = new_fig(w, h)
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 w h], 'PaperPositionMode', 'auto');
set(f, 'DefaultAxesFontName', 'Liberation Serif', ...
    'DefaultTextFontName', 'Liberation Serif', 'DefaultAxesFontSize', 9);
end

function new_ax(f)
ax = axes(f);
hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
set(ax, 'GridAlpha', 0.22, 'GridColor', [0.55 0.57 0.60], ...
    'TickDir', 'out', 'LineWidth', 0.7, ...
    'FontName', 'Liberation Serif', 'FontSize', 9);
end

function [H, d] = minor_chain(a)
n = numel(a) - 1;
[I, J] = ndgrid(1:n, 1:n);
idx = 2*J - I + 1;
H = zeros(n);
ok = idx >= 1 & idx <= n + 1;
H(ok) = a(idx(ok));
d = zeros(1, n);
for k = 1:n
    d(k) = det(H(1:k, 1:k));
end
end

function export_png(f, name, dir)
exportgraphics(f, fullfile(dir, name), 'Resolution', 300);
close(f);
end
