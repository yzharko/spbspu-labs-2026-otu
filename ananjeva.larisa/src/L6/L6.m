clear;
clc;
close all;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

Go = tf(2, [1 0.2 0]);
G0 = feedback(Go, 1);

delay = 0.05;
Go_delay = Go;
Go_delay.InputDelay = delay;
[Kcr, ~, omega_cr, ~] = margin(Go_delay);
Tcr = 2*pi / omega_cr;
Kp = 0.6*Kcr;
Ti = 0.5*Tcr;
Td = 0.125*Tcr;
C_zn = pid(Kp, Kp/Ti, Kp*Td);

option = pidtuneOptions('PhaseMargin', 70, 'DesignFocus', 'reference-tracking');
controllers = {C_zn, pidtune(Go, 'PID'), pidtune(Go, 'PID', 1, option)};
names = {'zn', 'auto_default', 'auto_tuned'};
labels = {'Зиглер-Николс', 'pidtune по умолчанию', 'pidtune с настройкой'};

response = cell(1, 3);
settling_time = zeros(1, 3);
overshoot = zeros(1, 3);
steady_error = zeros(1, 3);
phase_margin = zeros(1, 3);
gain_margin_db = zeros(1, 3);
stable = zeros(1, 3);

for k = 1:3
    response{k} = feedback(controllers{k}*Go, 1);
    info = stepinfo(response{k});
    settling_time(k) = info.SettlingTime;
    overshoot(k) = info.Overshoot;
    steady_error(k) = 1 - dcgain(response{k});
    [gm, pm] = margin(controllers{k}*Go);
    phase_margin(k) = pm;
    gain_margin_db(k) = 20*log10(gm);
    stable(k) = isstable(response{k});
end

info0 = stepinfo(G0);
[gm0, pm0] = margin(Go);
error0 = 1 - dcgain(G0);

fid = fopen(fullfile(resdir, 'summary.csv'), 'w');
fprintf(fid, 'system,Kp,Ki,Kd,Ti,Td,stable,Tpp,sigma,ess,Pm,Gm_db\n');
fprintf(fid, 'original,NaN,NaN,NaN,NaN,NaN,%d,%.6g,%.6g,%.6g,%.6g,%.6g\n', ...
    isstable(G0), info0.SettlingTime, info0.Overshoot, error0, pm0, 20*log10(gm0));
for k = 1:3
    C = controllers{k};
    fprintf(fid, '%s,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%.6g,%.6g,%.6g,%.6g,%.6g\n', ...
        names{k}, C.Kp, C.Ki, C.Kd, C.Kp/C.Ki, C.Kd/C.Kp, stable(k), ...
        settling_time(k), overshoot(k), steady_error(k), phase_margin(k), gain_margin_db(k));
end
fclose(fid);

closed = {G0, response{1}, response{2}, response{3}};
pole_names = {'original', 'zn', 'auto_default', 'auto_tuned'};
fid = fopen(fullfile(resdir, 'poles.csv'), 'w');
fprintf(fid, 'system,index,re,im\n');
for k = 1:4
    p = pole(closed{k});
    for j = 1:numel(p)
        fprintf(fid, '%s,%d,%.10g,%.10g\n', pole_names{k}, j, real(p(j)), imag(p(j)));
    end
end
fclose(fid);

t = linspace(0, 60, 1200);
y = step(G0, t);
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
plot(t, y, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
exportgraphics(f, fullfile(figdir, 'fig01_step_original.png'), 'Resolution', 300);

t = linspace(0, 30, 1000);
y = step(response{1}, t);
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
plot(t, y, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
exportgraphics(f, fullfile(figdir, 'fig02_step_zn.png'), 'Resolution', 300);

t = linspace(0, 30, 1200);
y1 = step(response{1}, t);
y2 = step(response{2}, t);
y3 = step(response{3}, t);
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 19 8]);
plot(t, y1, t, y2, t, y3, 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
legend(labels{:}, 'Location', 'best');
exportgraphics(f, fullfile(figdir, 'fig03_compare.png'), 'Resolution', 300);
