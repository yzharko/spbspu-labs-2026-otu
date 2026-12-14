clear; clc; close all;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

sigma_req = 5;
tp_req = 2.5;
tau = 0.1;

Go = tf(1, [1 1 1]);
G0 = feedback(Go, 1);
p0 = pole(G0);
S0 = stepinfo(G0);
Tpp0 = S0.SettlingTime;
sigma0 = S0.Overshoot;
e0 = dcgain(feedback(1, Go));
[Gm0, Pm0, ~, wc0] = margin(Go);

taus = [0.05; 0.1; 0.2];
n = numel(taus);
Kcr = zeros(n, 1);
Tcr = zeros(n, 1);
Kp = zeros(n, 1);
Ti = zeros(n, 1);
Td = zeros(n, 1);
Ki = zeros(n, 1);
Kd = zeros(n, 1);
stable = zeros(n, 1);
wc = zeros(n, 1);
pm = zeros(n, 1);
gm = zeros(n, 1);
Tpp = zeros(n, 1);
sigma = zeros(n, 1);
ess = zeros(n, 1);

for k = 1:n
    Gt = Go;
    Gt.InputDelay = taus(k);
    [Kcr(k), ~, wcr] = margin(Gt);
    Tcr(k) = 2*pi/wcr;
    Kp(k) = 0.6*Kcr(k);
    Ti(k) = 0.5*Tcr(k);
    Td(k) = 0.125*Tcr(k);
    Ki(k) = Kp(k)/Ti(k);
    Kd(k) = Kp(k)*Td(k);
    L = pid(Kp(k), Ki(k), Kd(k))*Go;
    G = feedback(L, 1);
    stable(k) = isstable(G);
    [gm(k), pm(k), ~, wc(k)] = margin(L);
    info = stepinfo(G);
    Tpp(k) = info.SettlingTime;
    sigma(k) = info.Overshoot;
    ess(k) = dcgain(feedback(1, L));
end

m = find(taus == tau);
names = {'zn_005'; 'zn_010'; 'zn_020'};
Gz = feedback(pid(Kp(m), Ki(m), Kd(m))*Go, 1);
pz = pole(Gz);

T = table({'original'; names{1}; names{2}; names{3}}, ...
    [double(isstable(G0)); stable], [wc0; wc], [Pm0; pm], ...
    [20*log10(Gm0); 20*log10(gm)], [Tpp0; Tpp], [sigma0; sigma], [e0; ess], ...
    'VariableNames', {'system', 'stable', 'wc', 'pm_deg', 'gm_db', ...
    'Tpp', 'sigma', 'ess'});
writetable(T, fullfile(resdir, 'summary.csv'));

T = table(names, taus, Kcr, Tcr, Kp, Ti, Td, Ki, Kd, ...
    'VariableNames', {'tuning', 'tau', 'Kcr', 'Tcr', 'Kp', 'Ti', 'Td', ...
    'Ki', 'Kd'});
writetable(T, fullfile(resdir, 'controller.csv'));

systems = {'original_closed'; 'zn_closed'};
values = {p0; pz};
sname = {};
sidx = [];
sre = [];
sim = [];
for k = 1:numel(systems)
    pk = values{k};
    [~, order] = sortrows([round(real(pk), 9), -imag(pk)]);
    pk = pk(order);
    nk = numel(pk);
    sname = [sname; repmat(systems(k), nk, 1)];
    sidx = [sidx; (1:nk).'];
    sre = [sre; round(real(pk), 6)];
    sim = [sim; round(imag(pk), 6)];
end
T = table(sname, sidx, sre, sim, 'VariableNames', {'system', 'index', 're', 'im'});
writetable(T, fullfile(resdir, 'poles.csv'));

t1 = linspace(0, 12, 2400).';
y1 = step(G0, t1);
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 19 7]);
plot(t1, y1, 'LineWidth', 1.2);
hold on; grid on; box on;
yline(1, ':', 'HandleVisibility', 'off');
yline(0.5, '--', 'HandleVisibility', 'off');
xline(Tpp0, ':', 'HandleVisibility', 'off');
xlabel('t, с'); ylabel('y(t)');
xlim([0 12]); ylim([0 1.1]);
text(7.2, 0.9, 'задание');
text(7.2, 0.42, sprintf('y_{уст} = %.2f', 0.5));
text(7.2, 0.28, sprintf('e_{уст} = %.2f', e0));
text(Tpp0 + 0.2, 0.08, sprintf('t_п = %.2f с', Tpp0));
exportgraphics(gcf, fullfile(figdir, 'fig01_step_original.png'), 'Resolution', 300);
close(gcf);

Gt = Go;
Gt.InputDelay = tau;
tc = 0:0.002:4*Tcr(m);
yc = step(feedback(Kcr(m)*Gt, 1), tc);
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 19 7]);
plot(tc, yc, 'LineWidth', 1.2);
hold on; grid on; box on;
yline(1, ':', 'HandleVisibility', 'off');
xlabel('t, с'); ylabel('y(t)');
exportgraphics(gcf, fullfile(figdir, 'fig02_kcr.png'), 'Resolution', 300);
close(gcf);

t3 = linspace(0, 8, 2400).';
y3 = step(Gz, t3);
[ym, km] = max(y3);
figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 19 7]);
plot(t3, y3, 'LineWidth', 1.2);
hold on; grid on; box on;
yline(1, ':', 'HandleVisibility', 'off');
yline(1.02, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
yline(0.98, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
yline(1.05, '--', 'HandleVisibility', 'off');
xline(tp_req, '--', 'HandleVisibility', 'off');
plot(t3(km), ym, 'o', 'MarkerFaceColor', 'w');
xlabel('t, с'); ylabel('y(t)');
text(0.62*8, 1.16, '\sigma = 5 %');
text(tp_req + 0.15, 0.1, sprintf('t_п = %.1f с', tp_req));
text(t3(km) + 0.2, ym + 0.06, sprintf('\\sigma = %.1f %%', sigma(m)));
text(4.6, 0.86, sprintf('T_{пп} = %.2f с', Tpp(m)));
exportgraphics(gcf, fullfile(figdir, 'fig03_step_zn.png'), 'Resolution', 300);
close(gcf);
