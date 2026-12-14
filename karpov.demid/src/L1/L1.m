function data = L1(draw)
if nargin == 0, draw = true; end
if exist('OCTAVE_VERSION','builtin'), pkg load control; end
t = (0:0.005:16)';
K = 2; T = 0.5; T1 = 0.5; T2 = 0.4;
[systems,labels] = links(K,T,T1,T2);
data.t = t;
data.h = zeros(length(t),11); data.w = data.h;
data.direct = zeros(11,2);
for i = 1:11
    [num,den] = tfdata(systems{i},'v');
    num = num(find(num,1):end); den = den(find(den,1):end);
    [q,r] = deconv(num,den);
    q = [0 0 q];
    data.direct(i,:) = q(end-1:end);
    if any(r)
        proper = tf(r,den);
        data.h(:,i) = step(proper,t);
        data.w(:,i) = impulse(proper,t);
    end
    data.h(:,i) = data.h(:,i) + q(end);
    if draw
        figure('Name',labels{i});
        subplot(2,1,1); plot(t,data.h(:,i)); grid on
        title(sprintf('%s: h(t), добавка %g delta',labels{i},q(end-1)));
        xlabel('t, с'); ylabel('h');
        subplot(2,1,2); plot(t,data.w(:,i)); grid on
        title(sprintf('w(t), добавка %g delta + %g delta''',q(end),q(end-1)));
        xlabel('t, с'); ylabel('w');
    end
end
data.T = T*[0.2 0.5 1 2 5];
data.T1 = T1*[1 0.5 0.2 0];
s = tf('s');
for j = 1:length(data.T)
    data.ap(:,j) = step(K/(data.T(j)*s+1),t);
end
for j = 1:length(data.T1)
    data.os(:,j) = step(K/(T2^2*s^2+data.T1(j)*s+1),t);
end
if draw
    figure; plot(t,data.ap); grid on; xlabel('t, с'); ylabel('h');
    legend(arrayfun(@(v) sprintf('T = %g',v),data.T,'UniformOutput',false));
    figure; plot(t,data.os); grid on; xlabel('t, с'); ylabel('h');
    legend(arrayfun(@(v) sprintf('T1 = %g',v),data.T1,'UniformOutput',false));
end
end

function [sys, labels] = links(K,T,T1,T2)
s = tf('s');
Tslow = max(T1, 2.5*T2);
sys = {K/s, K*s, tf(K), K/(T*s+1), K/(T2^2*s^2+Tslow*s+1), ...
       K/(T2^2*s^2+T1*s+1), K/(T*s^2+1), K/(s*(T*s+1)), ...
       K*s/(T*s+1), K*(T*s+1), K*(T*s+1)/s};
labels = {'Интегрирующее','Идеальное дифференцирующее','Усилительное', ...
    'Апериодическое 1-го порядка','Апериодическое 2-го порядка', ...
    'Колебательное','Консервативное','Инерционное интегрирующее', ...
    'Реальное дифференцирующее','Форсирующее','Изодромное'};
end
