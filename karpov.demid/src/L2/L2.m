function data = L2(draw)
if nargin == 0, draw = true; end
if exist('OCTAVE_VERSION','builtin'), pkg load control; end
A = [-1 -4 0; 0 0 1; 10 -107 -3];
B = [1; 0; 15]; C = [1 -8 0]; D = 1;
original = ss(A,B,C,D);
equivalent = tf([1 5 -7 -6],[1 4 110 147]);
data.t = (0:.001:10)';
signals = [ones(size(data.t)), 100*double(data.t < .01), sin(data.t)];
labels = {'Скачок','Импульс единичной площади','Синусоида'};
for k = 1:3
    input = signals(:,k);
    models = {original,equivalent};
    for j = 1:2
        discrete = c2d(models{j},.001,'zoh'); % постоянный вход
        data.y(:,j,k) = lsim(discrete,input,data.t);
    end
    data.error(k) = max(abs(data.y(:,1,k)-data.y(:,2,k)));
    if draw
        figure; plot(data.t,data.y(:,1,k),data.t,data.y(:,2,k),'--');
        grid on; xlabel('t, с'); ylabel('y'); title(labels{k});
        legend('Исходная схема','Эквивалентное звено');
    end
end
data.impulse = impulse(ss(A,B,C,0),data.t);
data.delta = D;
assert(max(data.error)<1e-7);
disp(data.error);
end