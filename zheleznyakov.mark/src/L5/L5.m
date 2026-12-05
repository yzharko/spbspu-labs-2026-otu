clear; clc; close all;

K = 363;
T1 = 0.1;
T2 = 0.02;
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

W0 = tf(K, conv([1 0], conv([T1 1], [T2 1])));
W0c = feedback(W0, 1);
p0 = pole(W0);
pc0 = pole(W0c);
[Gm0, Pm0, ~, Wcp0] = margin(W0);

b = fzero(@(x) peak_gain(feedback(desired_tf(K, x), 1)) - 1.5, [100 1000]);
Wzh = desired_tf(K, b);
Wzhc = feedback(Wzh, 1);
pzh = pole(Wzhc);
[Gmzh, Pmzh, ~, Wcpzh] = margin(Wzh);
[Mzh, wrzh] = peak_gain(Wzhc);
info = stepinfo(Wzhc);
Tppzh = info.SettlingTime;
sigmazh = info.Overshoot;

Wku = minreal(Wzh / W0);
zku = sort(abs(zero(Wku)));
pku = sort(abs(pole(Wku)));
Tz = 1 ./ zku;
Tp = 1 ./ pku;
alphaKU = Tz ./ Tp;
[knum, kden] = tfdata(Wku, 'v');
khf = knum(1) / kden(1);

W1 = minreal(Wku * W0, 1e-6);
W1c = feedback(W1, 1);
p1 = pole(W1c);
[Gm1, Pm1, ~, Wcp1] = margin(W1);
[M1, wr1] = peak_gain(W1c);
info = stepinfo(W1c);
Tpp1 = info.SettlingTime;
sigma1 = info.Overshoot;

stable = [double(all(real(pc0) < 0)); double(all(real(pzh) < 0)); ...
    double(all(real(p1) < 0))];
T = table({'original'; 'desired'; 'corrected'}, [K; K; K], ...
    stable, [Wcp0; Wcpzh; Wcp1], [Pm0; Pmzh; Pm1], ...
    [20*log10(Gm0); 20*log10(Gmzh); 20*log10(Gm1)], ...
    [NaN; Mzh; M1], [NaN; wrzh; wr1], [NaN; Tppzh; Tpp1], ...
    [NaN; sigmazh; sigma1], ...
    'VariableNames', {'system','K','stable','wc','pm_deg','gm_db', ...
    'M','wr','Tpp','sigma'});
writetable(T, fullfile(resdir, 'summary.csv'));

names = {'original_open'; 'original_closed'; 'desired_closed'; 'corrected_closed'};
poles = {p0; pc0; pzh; p1};
sname = {};
sidx = [];
sre = [];
sim = [];
for k = 1:numel(names)
    pk = poles{k};
    [~, order] = sortrows([round(real(pk), 9), -imag(pk)]);
    pk = pk(order);
    nk = numel(pk);
    sname = [sname; repmat(names(k), nk, 1)];
    sidx = [sidx; (1:nk).'];
    sre = [sre; round(real(pk), 6)];
    sim = [sim; round(imag(pk), 6)];
end
T = table(sname, sidx, sre, sim, 'VariableNames', {'system','index','re','im'});
writetable(T, fullfile(resdir, 'poles.csv'));

T = table((1:2).', zku, pku, Tz, Tp, alphaKU, repmat(khf, 2, 1), ...
    'VariableNames', {'section','zero_rad_s','pole_rad_s','T_zero', ...
    'T_pole','alpha','K_hf'});
writetable(T, fullfile(resdir, 'corrector.csv'));

t1 = linspace(0, 4.5/max(real(pc0)), 2500).';
y1 = step(W0c, t1);
figure('Color', 'w');
plot(t1, y1, 'LineWidth', 1.2);
grid on; box on;
xlabel('t, с'); ylabel('y(t)');
xlim([0 t1(end)]);
text(0.45*t1(end), 0.55*max(y1), 'процесс расходится');
exportgraphics(gcf, fullfile(figdir, 'fig01_step_original.png'), 'Resolution', 300);
close(gcf);

w = logspace(-1, 4, 4000);
H0 = squeeze(freqresp(W0, w));
Hd = squeeze(freqresp(Wzh, w));
figure('Color', 'w');
subplot(2, 1, 1);
semilogx(w, 20*log10(abs(H0)), w, 20*log10(abs(Hd)));
grid on; box on;
xlabel('ω, рад/с'); ylabel('L, дБ');
legend('исходная', 'желаемая', 'Location', 'southwest');
hold on;
xline(Wcp0, ':', 'HandleVisibility', 'off');
xline(Wcpzh, ':', 'HandleVisibility', 'off');
subplot(2, 1, 2);
semilogx(w, unwrap(angle(H0))*180/pi, w, unwrap(angle(Hd))*180/pi);
grid on; box on;
xlabel('ω, рад/с'); ylabel('φ, град');
exportgraphics(gcf, fullfile(figdir, 'fig02_bode_open.png'), 'Resolution', 300);
close(gcf);

wa = logspace(0, 4, 1800);
L0a = asym_lach(wa, K, [], [0, -1/T1, -1/T2]);
Lda = asym_lach(wa, K, [], [0, -b, -5*b]);
figure('Color', 'w');
semilogx(wa, L0a, wa, Lda);
grid on; box on;
xlabel('ω, рад/с'); ylabel('L, дБ');
ylim([-85 65]);
legend('исходная', 'желаемая', 'Location', 'southwest');
hold on;
xk = [1/T1, 1/T2, b, 5*b];
for i = 1:numel(xk), xline(xk(i), ':', 'HandleVisibility', 'off'); end
exportgraphics(gcf, fullfile(figdir, 'fig03_lach_asymptotic.png'), 'Resolution', 300);
close(gcf);

wk = logspace(0, 4, 3000);
L0k = asym_lach(wk, K, [], [0, -1/T1, -1/T2]);
Ldk = asym_lach(wk, K, [], [0, -b, -5*b]);
Lka = Ldk - L0k;
Hk = squeeze(freqresp(Wku, wk));
figure('Color', 'w');
semilogx(wk, Lka, wk, 20*log10(abs(Hk)));
grid on; box on;
xlabel('ω, рад/с'); ylabel('L, дБ');
legend('асимптотическая', 'точная', 'Location', 'northwest');
hold on;
xk = [zku; pku];
for i = 1:numel(xk), xline(xk(i), ':', 'HandleVisibility', 'off'); end
exportgraphics(gcf, fullfile(figdir, 'fig04_lku.png'), 'Resolution', 300);
close(gcf);

t5 = linspace(0, 2.5*Tpp1, 3000).';
y5 = step(W1c, t5);
[ym, km] = max(y5);
figure('Color', 'w');
plot(t5, y5, 'LineWidth', 1.2);
hold on; grid on; box on;
yline(1, '--');
yline(1.02, ':');
yline(0.98, ':');
xline(Tpp1, ':', 'HandleVisibility', 'off');
plot(t5(km), ym, 'o', 'MarkerFaceColor', 'w');
xlabel('t, с'); ylabel('y(t)');
xlim([0 t5(end)]);
text(0.55*t5(end), 1.06, 'полоса ±2 %');
text(1.05*Tpp1, 0.15, sprintf('T_{пп} = %.3f с', Tpp1));
text(t5(km) + 0.002, ym + 0.03, sprintf('\\sigma = %.1f %%', sigma1));
exportgraphics(gcf, fullfile(figdir, 'fig05_step_corrected.png'), 'Resolution', 300);
close(gcf);

wc = logspace(-1, 4, 4000);
Hc = squeeze(freqresp(W1c, wc));
Mdb = 20*log10(M1);
figure('Color', 'w');
subplot(2, 1, 1);
semilogx(wc, 20*log10(abs(Hc)));
grid on; box on;
xlabel('ω, рад/с'); ylabel('L, дБ');
hold on;
yline(Mdb, ':');
plot(wr1, Mdb, 'o', 'MarkerFaceColor', 'w');
subplot(2, 1, 2);
semilogx(wc, unwrap(angle(Hc))*180/pi);
grid on; box on;
xlabel('ω, рад/с'); ylabel('φ, град');
exportgraphics(gcf, fullfile(figdir, 'fig06_bode_closed.png'), 'Resolution', 300);
close(gcf);

function W = desired_tf(K, b)
W = tf(K, conv([1 0], conv([1/b 1], [1/(5*b) 1])));
end

function [M, wr] = peak_gain(W)
w = logspace(-2, 6, 20000);
mag = abs(squeeze(freqresp(W, w)));
[M, k] = max(mag);
M = M / dcgain(W);
wr = w(k);
end

function L = asym_lach(w, K, z, p)
w = w(:).';
zz = abs(z(:));
zz = zz(zz > 0);
pp = abs(p(:));
pp = pp(pp > 0);
L = 20*log10(K) - 20*log10(w);
L = L + 20*sum(log10(max(w, zz)./zz), 1);
L = L - 20*sum(log10(max(w, pp)./pp), 1);
end
