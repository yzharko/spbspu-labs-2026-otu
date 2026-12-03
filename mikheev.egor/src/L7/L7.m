clear;
clc;
close all;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

A = [0.5 -10; 1 -2];
B = [0; 1];
C = [3 1];
M = [4 0; -2 0.5];

An = M \ (A*M);
Bn = M \ B;
Cn = C*M;

syms s
W = simplify(C*((s*eye(2)-A)\B));
[num, den] = ss2tf(A, B, C, 0);
Wtf = tf(num, den);

a1 = den(2)/den(1);
a0 = den(3)/den(1);
b1 = num(2)/den(1);
b0 = num(3)/den(1);

Ac = [0 -a0; 1 -a1];
Bc = [1; 0];
Cc = [b1 b0 - a1*b1];
Ao = Ac.';
Bo = Cc.';
Co = Bc.';

U = ctrb(A, B);
N = obsv(A, C);
rankU = rank(U);
rankN = rank(N);
p = eig(A);

cfg = struct('name', {}, 'sys', {});
cfg(1) = struct('name', 'original', 'sys', ss(A,B,C,0));
cfg(2) = struct('name', 'new_basis', 'sys', ss(An,Bn,Cn,0));
cfg(3) = struct('name', 'transfer_function', 'sys', Wtf);
cfg(4) = struct('name', 'controllable', 'sys', ss(Ac,Bc,Cc,0));
cfg(5) = struct('name', 'observable', 'sys', ss(Ao,Bo,Co,0));

t = 0:0.01:8;
for k = 1:numel(cfg)
    cfg(k).y = step(cfg(k).sys, t);
    cfg(k).err = max(abs(cfg(k).y - cfg(1).y));
end

keys = {'variant','num1','num0','den2','den1','den0','a0','a1','b0','b1', ...
        'An11','An12','An21','An22','Bn1','Bn2','Cn1','Cn2', ...
        'Ac11','Ac12','Ac21','Ac22','Bc1','Bc2','Cc1','Cc2', ...
        'Ao11','Ao12','Ao21','Ao22','Bo1','Bo2','Co1','Co2', ...
        'rankU','rankN','pole_re1','pole_im1','pole_re2','pole_im2','stable'};
values = {5, num(2), num(3), den(1), den(2), den(3), a0, a1, b0, b1, ...
          An(1,1), An(1,2), An(2,1), An(2,2), Bn(1), Bn(2), Cn(1), Cn(2), ...
          Ac(1,1), Ac(1,2), Ac(2,1), Ac(2,2), Bc(1), Bc(2), Cc(1), Cc(2), ...
          Ao(1,1), Ao(1,2), Ao(2,1), Ao(2,2), Bo(1), Bo(2), Co(1), Co(2), ...
          rankU, rankN, real(p(1)), imag(p(1)), real(p(2)), imag(p(2)), isstable(cfg(1).sys)};

fid = fopen(fullfile(resdir, 'summary.csv'), 'w');
fprintf(fid, 'key,value\n');
for k = 1:numel(keys)
    fprintf(fid, '%s,%.10g\n', keys{k}, values{k});
end
fclose(fid);

fid = fopen(fullfile(resdir, 'errors.csv'), 'w');
fprintf(fid, 'model,max_error\n');
for k = 2:numel(cfg)
    fprintf(fid, '%s,%.10g\n', cfg(k).name, cfg(k).err);
end
fclose(fid);

plot_set(t, {cfg(1).y, cfg(2).y, cfg(3).y}, ...
    {'Исходная модель', 'Новый базис', 'Передаточная функция'}, ...
    fullfile(figdir, 'fig02_step_models.png'));
plot_set(t, {cfg(1).y, cfg(4).y, cfg(5).y}, ...
    {'Исходная модель', 'Управляемая форма', 'Наблюдаемая форма'}, ...
    fullfile(figdir, 'fig05_step_canonical.png'));

fprintf('W(s) = %s\n', char(W));

function plot_set(t, y, names, path)
    f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
    styles = {'k-', 'b--', 'r:'};
    hold on;
    for k = 1:numel(y)
        plot(t, y{k}, styles{k}, 'LineWidth', 1.2);
    end
    grid on;
    xlabel('t, с');
    ylabel('y(t)');
    xlim([0 t(end)]);
    legend(names, 'Location', 'best');
    exportgraphics(f, path, 'Resolution', 300);
end
