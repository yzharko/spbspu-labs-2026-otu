clear;
clc;
close all;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
figdir = fullfile(root, 'materials', 'figs');
resdir = fullfile(root, 'materials', 'results');
if ~exist(figdir, 'dir'), mkdir(figdir); end
if ~exist(resdir, 'dir'), mkdir(resdir); end

A = [1 2; -10 -3];
B = [0; 1];
C = [8 2];
M = [-1 0; 0 -1];

M_inv = inv(M);
A_new = M_inv*A*M;
B_new = M_inv*B;
C_new = C*M;

syms s
W_sym = simplify(C*inv(s*eye(2)-A)*B);
[num, den] = ss2tf(A, B, C, 0);
transfer = tf(num, den);

a0 = den(3)/den(1);
a1 = den(2)/den(1);
b0 = num(3)/den(1);
b1 = num(2)/den(1);

A_controllable = [0 -a0; 1 -a1];
B_controllable = [1; 0];
C_controllable = [b1 b0 - a1*b1];
A_observable = A_controllable.';
B_observable = C_controllable.';
C_observable = B_controllable.';

controllability = ctrb(A, B);
observability = obsv(A, C);
rank_controllability = rank(controllability);
rank_observability = rank(observability);

names = {'original', 'new_basis', 'transfer_function', 'controllable', 'observable'};

t = 0:0.01:8;
response = {step(A, B, C, 0, 1, t), step(A_new, B_new, C_new, 0, 1, t), step(transfer, t), ...
            step(A_controllable, B_controllable, C_controllable, 0, 1, t), ...
            step(A_observable, B_observable, C_observable, 0, 1, t)};
max_error = cellfun(@(y) max(abs(y - response{1})), response);

poles = pole(transfer);
keys = {'variant', 'num1', 'num0', 'den2', 'den1', 'den0', ...
        'a0', 'a1', 'b0', 'b1', ...
        'An11', 'An12', 'An21', 'An22', 'Bn1', 'Bn2', 'Cn1', 'Cn2', ...
        'Ac11', 'Ac12', 'Ac21', 'Ac22', 'Bc1', 'Bc2', 'Cc1', 'Cc2', ...
        'Ao11', 'Ao12', 'Ao21', 'Ao22', 'Bo1', 'Bo2', 'Co1', 'Co2', ...
        'rankU', 'rankN', 'pole_re1', 'pole_im1', 'pole_re2', 'pole_im2', 'stable'};
values = {10, num(2), num(3), den(1), den(2), den(3), ...
          a0, a1, b0, b1, ...
          A_new(1,1), A_new(1,2), A_new(2,1), A_new(2,2), B_new(1), B_new(2), C_new(1), C_new(2), ...
          A_controllable(1,1), A_controllable(1,2), A_controllable(2,1), A_controllable(2,2), ...
          B_controllable(1), B_controllable(2), C_controllable(1), C_controllable(2), ...
          A_observable(1,1), A_observable(1,2), A_observable(2,1), A_observable(2,2), ...
          B_observable(1), B_observable(2), C_observable(1), C_observable(2), ...
          rank_controllability, rank_observability, ...
          real(poles(1)), imag(poles(1)), real(poles(2)), imag(poles(2)), isstable(transfer)};

fid = fopen(fullfile(resdir, 'summary.csv'), 'w');
fprintf(fid, 'key,value\n');
for k = 1:numel(keys)
    fprintf(fid, '%s,%.10g\n', keys{k}, values{k});
end
fclose(fid);

fid = fopen(fullfile(resdir, 'errors.csv'), 'w');
fprintf(fid, 'model,max_error\n');
for k = 2:numel(names)
    fprintf(fid, '%s,%.10g\n', names{k}, max_error(k));
end
fclose(fid);

f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
plot(t, response{1}, 'k-', t, response{2}, 'b--', t, response{3}, 'r:', 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
legend('Исходная модель', 'Новый базис', 'Передаточная функция', 'Location', 'best');
exportgraphics(f, fullfile(figdir, 'fig02_step_models.png'), 'Resolution', 300);

f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 17 8]);
plot(t, response{1}, 'k-', t, response{4}, 'b--', t, response{5}, 'r:', 'LineWidth', 1.2);
grid on;
xlabel('t, с');
ylabel('y(t)');
xlim([0 t(end)]);
legend('Исходная модель', 'Управляемая форма', 'Наблюдаемая форма', 'Location', 'best');
exportgraphics(f, fullfile(figdir, 'fig05_step_canonical.png'), 'Resolution', 300);
