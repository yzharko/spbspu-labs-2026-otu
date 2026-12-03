clear;
clc;
close all;

%% 1. Исходная модель и замена базиса, вариант 2
A = [-0.5 2; -12 -4];
B = [1; 1];
C = [5 0.5];
M = [1 5; 0 2];
D = 0;
sys = ss(A, B, C, D);

Anew = M \ (A*M);
Bnew = M \ B;
Cnew = C*M;
sysNew = ss(Anew, Bnew, Cnew, D);
fprintf('Новый базис:\n');
disp(Anew)
disp(Bnew)
disp(Cnew)

%% 2. Передаточная функция из аналитического расчёта
num = [5.5 24.25];
den = [1 4.5 26];
W = tf(num, den);

%% 3. Критерий Калмана и канонические формы
U = ctrb(A, B);
N = obsv(A, C);
fprintf('Управляемость: ранг %d, det = %.2f.\n', rank(U), det(U));
fprintf('Наблюдаемость: ранг %d, det = %.2f.\n', rank(N), det(N));

a1 = den(2);
a0 = den(3);
Ac = [0 -a0; 1 -a1];
Bc = [1; 0];
Cc = [num(1), num(2) - a1*num(1)];
Ao = Ac.';
Bo = Cc.';
Co = Bc.';
Tc = U / ctrb(Ac, Bc);
To = N \ obsv(Ao, Co);
sysC = ss(Ac, Bc, Cc, D);
sysO = ss(Ao, Bo, Co, D);

%% 4. Проверка передаточных функций и откликов
models = {sys, sysNew, sysC, sysO};
names = {'Исходная', 'Новый базис', 'Управляемая форма', 'Наблюдаемая форма'};
t = (0:0.01:10).';
y = zeros(numel(t), numel(models));
tfError = zeros(1, numel(models));
yTf = step(W, t);
for k = 1:numel(models)
    [Ak, Bk, Ck, Dk] = ssdata(models{k});
    [numK, denK] = ss2tf(Ak, Bk, Ck, Dk);
    numRef = [zeros(1,numel(numK)-numel(num)), num];
    tfError(k) = max(abs([numK-numRef, denK-den]));
    y(:,k) = step(models{k}, t);
end
stepError = max(abs(y-yTf), [], 1);
fprintf('Установившееся значение y = %.6f.\n', dcgain(W));
for k = 1:numel(models)
    fprintf('%s: отклонение коэффициентов %.2e, отклонение отклика %.2e.\n', ...
        names{k}, tfError(k), stepError(k));
end

%% 5. Графики
figures = gobjects(2,1);
figures(1) = figure('Theme','light','Name','Проверка замены базиса', ...
    'Position',[80 80 810 470]);
plot(t,y(:,1),'-','LineWidth',2.4);
hold on;
plot(t,y(:,2),'--','LineWidth',1.8);
plot(t,yTf,':','LineWidth',1.5);
grid on;
xlabel('t, с'); ylabel('y(t)');
title('Отклик на единичную ступеньку');
legend('Исходная модель','Новый базис','Передаточная функция', ...
    'Location','southeast');

figures(2) = figure('Theme','light','Name','Проверка канонических форм', ...
    'Position',[110 110 810 470]);
plot(t,y(:,1),'-','LineWidth',2.4);
hold on;
plot(t,y(:,3),'--','LineWidth',1.8);
plot(t,y(:,4),':','LineWidth',1.5);
grid on;
xlabel('t, с'); ylabel('y(t)');
title('Исходная модель и канонические формы');
legend('Исходная модель','Управляемая форма','Наблюдаемая форма', ...
    'Location','southeast');
