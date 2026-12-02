clear; clc; close all;

K = 100;
T = [0.05 0.02 0.002];
w0 = 1 ./ T;
base = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(base, 'materials', 'figs');
resdir = fullfile(base, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

d0 = conv(conv(conv([1 0], [T(1) 1]), [T(2) 1]), [T(3) 1]);
W0 = tf(K, d0);

ce = d0 + [0 0 0 0 K];
D1 = ce(2); D2 = ce(2)*ce(3) - ce(1)*ce(4);
D3 = ce(2)*ce(3)*ce(4) - ce(1)*ce(4)^2 - ce(2)^2*ce(5); D4 = ce(5)*D3;

wdes = @(x) tf(K, [conv(conv([1/x 1], [1/(5*x) 1]), [1/(10*x) 1]), 0]);
b = fzero(@(x) quality(feedback(wdes(x), 1), 0.6) - 24.5, [60 400]);
wd = [b 5*b 10*b];
Wd = wdes(b);
Wku = tf(conv(conv([T(1) 1], [T(2) 1]), [T(3) 1]), ...
    conv(conv([1/b 1], [1/(5*b) 1]), [1/(10*b) 1]));
Wc = minreal(Wku * W0, 1e-6);

w = logspace(-1, 4, 4000).';
Wop = {W0, Wd, Wc};
for i = 1:3
    Wcl{i} = feedback(Wop{i}, 1);
    p = pole(Wcl{i});
    [~, k] = sort(real(p));
    Pcl{i} = p(k);
    stable(i) = all(real(p) < 0);
    [Gm, Pm, ~, Wcp] = margin(Wop{i});
    wc(i) = Wcp;
    pm(i) = Pm;
    gm(i) = 20*log10(Gm);
    h{i} = squeeze(freqresp(Wop{i}, w));
    hc{i} = squeeze(freqresp(Wcl{i}, w));
    if stable(i)
        [M(i), k] = max(abs(hc{i}));
        wr(i) = w(k);
        s = stepinfo(Wcl{i});
        Tpp(i) = s.SettlingTime;
        sig(i) = s.Overshoot;
    else
        M(i) = NaN; wr(i) = NaN; Tpp(i) = NaN; sig(i) = NaN;
    end
end

figure;
step(Wcl{1}, 0.6); grid on;
exportgraphics(gcf, fullfile(figdir, 'fig01_step_original.png'), 'Resolution', 300);

figure;
subplot(2,1,1);
semilogx(w, 20*log10(abs(h{1})), w, 20*log10(abs(h{2})));
hold on; plot(wc(1:2), [0 0], 'o'); grid on;
ylabel('L, дБ'); legend('исходная', 'желаемая', 'Location', 'best');
subplot(2,1,2);
semilogx(w, unwrap(angle(h{1}))*180/pi, w, unwrap(angle(h{2}))*180/pi);
grid on; ylabel('\phi, град'); xlabel('\omega, рад/с');
exportgraphics(gcf, fullfile(figdir, 'fig02_bode_open.png'), 'Resolution', 300);

L0 = asym(w, K, w0);
Ld = asym(w, K, wd);
figure;
semilogx(w, L0, w, Ld);
hold on; plot(w0(:), asym(w0(:), K, w0), 'o', wd(:), asym(wd(:), K, wd), 's');
grid on; xlabel('\omega, рад/с'); ylabel('L, дБ');
legend('L_0', 'L_ж', 'Location', 'best');
exportgraphics(gcf, fullfile(figdir, 'fig03_lach_asymptotic.png'), 'Resolution', 300);

figure;
semilogx(w, Ld - L0, w, 20*log10(abs(squeeze(freqresp(Wku, w)))));
grid on; xlabel('\omega, рад/с'); ylabel('L_{ку}, дБ');
legend('асимптотическая', 'точная', 'Location', 'best');
exportgraphics(gcf, fullfile(figdir, 'fig04_lku.png'), 'Resolution', 300);

t = linspace(0, 0.3, 4000).';
y = step(Wcl{3}, t);
figure;
plot(t, y); hold on;
yline([0.98 1.02], ':'); yline(1, '-.');
xline(Tpp(3), '--');
[pk, k] = max(y);
plot(t(k), pk, 'o');
grid on; xlabel('t, с'); ylabel('y(t), отн. ед.');
exportgraphics(gcf, fullfile(figdir, 'fig05_step_corrected.png'), 'Resolution', 300);

figure;
subplot(2,1,1);
semilogx(w, 20*log10(abs(hc{3}))); hold on;
[~, k] = max(abs(hc{3}));
plot(w(k), 20*log10(M(3)), 'o'); grid on; ylabel('L, дБ');
subplot(2,1,2);
semilogx(w, unwrap(angle(hc{3}))*180/pi); grid on;
ylabel('\phi, град'); xlabel('\omega, рад/с');
exportgraphics(gcf, fullfile(figdir, 'fig06_bode_closed.png'), 'Resolution', 300);

fid = fopen(fullfile(resdir, 'summary.csv'), 'w');
fprintf(fid, 'system,K,stable,wc,pm_deg,gm_db,M,wr,Tpp,sigma\n');
nm = {'original', 'desired', 'corrected'};
for i = 1:3
    fprintf(fid, '%s,%g,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n', ...
        nm{i}, K, stable(i), wc(i), pm(i), gm(i), M(i), wr(i), Tpp(i), sig(i));
end
fclose(fid);

fid = fopen(fullfile(resdir, 'poles.csv'), 'w');
fprintf(fid, 'system,index,re,im\n');
Pall = {pole(W0), Pcl{1}, Pcl{2}, Pcl{3}};
nm = {'original_open', 'original_closed', 'desired_closed', 'corrected_closed'};
for i = 1:4
    for k = 1:numel(Pall{i})
        fprintf(fid, '%s,%d,%.6f,%.6f\n', nm{i}, k, real(Pall{i}(k)), imag(Pall{i}(k)));
    end
end
fclose(fid);

Khf = prod(wd ./ w0);
fid = fopen(fullfile(resdir, 'corrector.csv'), 'w');
fprintf(fid, 'section,zero_rad_s,pole_rad_s,T_zero,T_pole,alpha,K_hf\n');
for i = 1:3
    fprintf(fid, '%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n', i, w0(i), wd(i), ...
        1/w0(i), 1/wd(i), wd(i)/w0(i), Khf);
end
fclose(fid);

function s = quality(W, Tg)
t = linspace(0, Tg, 6001).';
y = step(W, t);
s = 100*(max(y) - y(end))/y(end);
end

function L = asym(w, K, wp)
w = w(:);
L = 20*log10(K) - 20*log10(w);
for p = wp(:).'
    L = L - 20*max(log10(w/p), 0);
end
end
