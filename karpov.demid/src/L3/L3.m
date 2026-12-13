function data = L3(draw)
if nargin == 0, draw = true; end
if exist('OCTAVE_VERSION','builtin'), pkg load control; end
data.omega = logspace(-2,2,901)';
settings = [2 .5 .5 .4; 1 .5 .5 .4; 4 .5 .5 .4; 2 1 1 .8];
for j = 1:size(settings,1)
    p = num2cell(settings(j,:));
    [systems,labels] = links(p{:});
    for i = 1:11
        sys = systems{i}; freq = data.omega;
        [mag,phase] = bode(sys,freq);
        [re,im] = nyquist(sys,freq);
        data.db(:,i,j) = 20*log10(mag(:));
        phase = phase(:);
        if i == 7
            phase(freq < 1/sqrt(p{2})) = 0;
            phase(freq > 1/sqrt(p{2})) = -180;
            [~,gap] = min(abs(freq-1/sqrt(p{2})));
            re(gap) = NaN; im(gap) = NaN;
            data.db(gap,i,j) = NaN; phase(gap) = NaN;
        end
        data.phase(:,i,j) = phase;
        data.z(:,i,j) = complex(re(:),im(:));
    end
end
if draw
    tags = {'вариант','K = 1','K = 4','постоянные удвоены'};
    for i = 1:11
        figure('Name',labels{i});
        subplot(3,1,1); semilogx(freq,squeeze(data.db(:,i,:))); grid on
        ylabel('L, дБ'); title(labels{i}); legend(tags);
        subplot(3,1,2); semilogx(freq,squeeze(data.phase(:,i,:))); grid on
        ylabel('Фаза, град'); xlabel('Частота, рад/с');
        subplot(3,1,3);
        z = squeeze(data.z(:,i,:)); plot(real(z),imag(z)); grid on
        xlabel('Re W'); ylabel('Im W'); title('Положительные частоты');
    end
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
