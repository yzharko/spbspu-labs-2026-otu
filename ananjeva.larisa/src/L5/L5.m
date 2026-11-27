clear; clc; close all;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

K = 200;
T = 0.2;
Mreq = 1.5;
Sreq = 37;

num0 = K;
den0 = [T 1 0];
W0 = tf(num0, den0);
F0 = feedback(W0, 1);

char_eq = den0 + [0 0 num0];

[Am0, Pm0, ~, wc0] = margin(W0);
[M0, wr0] = getPeakGain(F0);
i0 = stepinfo(F0);
Tpp0 = i0.SettlingTime;
sigma0 = i0.Overshoot;

zeta = sqrt((1 - sqrt(1 - 1/Mreq^2))/2);
b = 4*K*zeta^2;
Wd = tf(K, [1/b 1 0]);
Fd = feedback(Wd, 1);

[Amd, Pmd, ~, wcd] = margin(Wd);
[Md, wrd] = getPeakGain(Fd);
id = stepinfo(Fd);
Tppd = id.SettlingTime;
sigmad = id.Overshoot;

T1 = T;
T2 = 1/b;
alpha = T1/T2;
Wku = tf([T1 1], [T2 1]);
Wc = minreal(Wku*W0);
Fcorr = feedback(Wc, 1);

[Amc, Pmc, ~, wcc] = margin(Wc);
[Mc, wrc] = getPeakGain(Fcorr);
ic = stepinfo(Fcorr);
Tppc = ic.SettlingTime;
sigmac = ic.Overshoot;

systems = {'original', 'desired', 'corrected'};
Wopen = {W0, Wd, Wc};
Wclosed = {F0, Fd, Fcorr};

fid = fopen(fullfile(resdir, 'summary.csv'), 'w');
fprintf(fid, 'system,K,stable,wc,pm_deg,gm_db,M,wr,Tpp,sigma\n');
for i = 1:3
    [Am, Pm, ~, wc] = margin(Wopen{i});
    [M, wr] = getPeakGain(Wclosed{i});
    info = stepinfo(Wclosed{i});
    stable = all(real(pole(Wclosed{i})) < 0);
    fprintf(fid, '%s,%d,%d,%.6f,%.6f,%.6g,%.6f,%.6f,%.6f,%.6f\n', ...
        systems{i}, K, stable, wc, Pm, 20*log10(Am), M, wr, ...
        info.SettlingTime, info.Overshoot);
end
fclose(fid);

poles = {pole(W0), pole(F0), pole(Fd), pole(Fcorr)};
ptag = {'original_open', 'original_closed', 'desired_closed', 'corrected_closed'};
fid = fopen(fullfile(resdir, 'poles.csv'), 'w');
fprintf(fid, 'system,index,re,im\n');
for i = 1:4
    p = poles{i};
    for j = 1:numel(p)
        fprintf(fid, '%s,%d,%.6f,%.6f\n', ptag{i}, j, real(p(j)), imag(p(j)));
    end
end
fclose(fid);

fid = fopen(fullfile(resdir, 'corrector.csv'), 'w');
fprintf(fid, 'section,zero_rad_s,pole_rad_s,T_zero,T_pole,alpha,K_hf\n');
fprintf(fid, '1,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', ...
    1/T1, b, T1, T2, alpha, alpha);
fclose(fid);

figure('Name', 'Исходная САУ');
step(F0);
grid on;
title('Переходная характеристика исходной САУ');
exportgraphics(gcf, fullfile(figdir, 'fig01_step_original.png'), 'Resolution', 300);

figure('Name', 'ЛАЧХ и ЛФЧХ исходной и желаемой САУ');
bode(W0, Wd);
grid on;
title('ЛАЧХ и ЛФЧХ исходной и желаемой САУ');
for ax = findobj(gcf, 'Type', 'axes')'
    xline(ax, wc0, '--');
    xline(ax, wcd, '--');
end
exportgraphics(gcf, fullfile(figdir, 'fig02_bode_open.png'), 'Resolution', 300);

w = logspace(-1, 3, 1000).';
L0 = 20*log10(K) - 20*log10(w) - 20*max(0, log10(w/(1/T)));
Ld = 20*log10(K) - 20*log10(w) - 20*max(0, log10(w/b));

figure('Name', 'Асимптотические ЛАЧХ');
semilogx(w, L0, w, Ld);
grid on;
xlabel('\omega, рад/с');
ylabel('L, дБ');
title('Асимптотические ЛАЧХ исходной и желаемой САУ');
xline(1/T, '--');
xline(b, '--');
legend('L_0', 'L_ж', 'Location', 'southwest');
exportgraphics(gcf, fullfile(figdir, 'fig03_lach_asymptotic.png'), 'Resolution', 300);

Lku = Ld - L0;
Lku_exact = 20*log10(abs(squeeze(freqresp(Wku, w))));

figure('Name', 'ЛАЧХ ПКУ');
semilogx(w, Lku, '-', w, Lku_exact, '--');
grid on;
xlabel('\omega, рад/с');
ylabel('L_{ку}, дБ');
title('ЛАЧХ корректирующего устройства');
legend('асимптотическая', 'точная', 'Location', 'southeast');
exportgraphics(gcf, fullfile(figdir, 'fig04_lku.png'), 'Resolution', 300);

figure('Name', 'Скорректированная САУ');
[y, t] = step(Fcorr);
[ymax, imax] = max(y);
plot(t, y);
hold on;
plot(t(imax), ymax, 'o');
yline(1.02, ':');
yline(0.98, ':');
xline(Tppc, '--');
grid on;
title('Переходная характеристика скорректированной САУ');
exportgraphics(gcf, fullfile(figdir, 'fig05_step_corrected.png'), 'Resolution', 300);

figure('Name', 'Частотные характеристики скорректированной САУ');
bode(Fcorr);
grid on;
title('ЛАЧХ и ЛФЧХ скорректированной замкнутой САУ');
for ax = findobj(gcf, 'Type', 'axes')'
    xline(ax, wrc, '--');
    if contains(ax.YLabel.String, 'Magnitude')
        yline(ax, 20*log10(Mc), ':');
    end
end
exportgraphics(gcf, fullfile(figdir, 'fig06_bode_closed.png'), 'Resolution', 300);
