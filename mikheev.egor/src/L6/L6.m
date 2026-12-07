clear;
clc;
close all;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

s = tf('s');
Go = 1 / ((s + 0.1)^2*(s + 1));
G0 = feedback(Go, 1);

[y, t] = step(Go, linspace(0, 200, 20001));
dy = gradient(y, t);
[~, i] = max(dy);
L = t(i) - y(i)/dy(i);
T = dcgain(Go)/dy(i);
Kp = 1.2*T/L;
Ti = 2*L;
Td = 0.5*L;

cfg(1).name = 'zn';
cfg(1).C = pid(Kp, Kp/Ti, Kp*Td);
cfg(1).label = 'Зиглер-Николс';
cfg(2).name = 'auto_default';
cfg(2).C = pidtune(Go, 'PID');
cfg(2).label = 'pidtune по умолчанию';
option = pidtuneOptions('PhaseMargin', 60, 'DesignFocus', 'reference-tracking');
cfg(3).name = 'auto_tuned';
cfg(3).C = pidtune(Go, 'PID', 0.4, option);
cfg(3).label = 'pidtune с настройкой';

for k = 1:3
    cfg(k).loop = cfg(k).C*Go;
    cfg(k).G = feedback(cfg(k).loop, 1);
    cfg(k).stable = isstable(cfg(k).G);
    [gm, pm] = margin(cfg(k).loop);
    cfg(k).gm_db = 20*log10(gm);
    cfg(k).pm = pm;
    if cfg(k).stable
        info = stepinfo(cfg(k).G);
        cfg(k).Tpp = info.SettlingTime;
        cfg(k).sigma = info.Overshoot;
        cfg(k).ess = 1 - dcgain(cfg(k).G);
    else
        cfg(k).Tpp = NaN;
        cfg(k).sigma = NaN;
        cfg(k).ess = NaN;
    end
end

[gm0, pm0] = margin(Go);

fid = fopen(fullfile(resdir, 'summary.csv'), 'w');
fprintf(fid, 'system,Kp,Ki,Kd,Ti,Td,stable,Tpp,sigma,ess,Pm,Gm_db\n');
fprintf(fid, 'original,NaN,NaN,NaN,NaN,NaN,%d,NaN,NaN,NaN,%.6g,%.6g\n', ...
    isstable(G0), pm0, 20*log10(gm0));
for k = 1:3
    C = cfg(k).C;
    fprintf(fid, '%s,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%.6g,%.6g,%.6g,%.6g,%.6g\n', ...
        cfg(k).name, C.Kp, C.Ki, C.Kd, C.Kp/C.Ki, C.Kd/C.Kp, cfg(k).stable, ...
        cfg(k).Tpp, cfg(k).sigma, cfg(k).ess, cfg(k).pm, cfg(k).gm_db);
end
fclose(fid);

closed = {G0, cfg(1).G, cfg(2).G, cfg(3).G};
names = {'original', 'zn', 'auto_default', 'auto_tuned'};
fid = fopen(fullfile(resdir, 'poles.csv'), 'w');
fprintf(fid, 'system,index,re,im\n');
for k = 1:4
    p = pole(closed{k});
    for j = 1:numel(p)
        fprintf(fid, '%s,%d,%.10g,%.10g\n', names{k}, j, real(p(j)), imag(p(j)));
    end
end
fclose(fid);

t = linspace(0, 20, 1000);
y = step(G0, t);
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
plot(t, y, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
ylim([-2 20]);
exportgraphics(f, fullfile(figdir, 'fig01_step_original.png'), 'Resolution', 300);

t = linspace(0, 30, 1200);
y = step(cfg(1).G, t);
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
plot(t, y, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
exportgraphics(f, fullfile(figdir, 'fig02_step_zn.png'), 'Resolution', 300);

t = linspace(0, 50, 2000);
y1 = step(cfg(1).G, t);
y2 = step(cfg(2).G, t);
y3 = step(cfg(3).G, t);
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 19 9]);
subplot(1, 2, 1);
plot(t, y1, t, y2, t, y3, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
title('Общий вид');
legend(cfg(1).label, cfg(2).label, cfg(3).label, 'Location', 'best');
subplot(1, 2, 2);
t = linspace(0, 15, 1000);
y1 = step(cfg(1).G, t);
y2 = step(cfg(2).G, t);
y3 = step(cfg(3).G, t);
plot(t, y1, t, y2, t, y3, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
title('Увеличение');
exportgraphics(f, fullfile(figdir, 'fig03_compare.png'), 'Resolution', 300);
