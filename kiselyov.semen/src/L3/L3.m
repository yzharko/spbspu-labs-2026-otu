function data = L3()
K = 4;
T = 1.5;
T1 = 1.6;
T2 = 2;
w = logspace(-2,2,801)';
names = {'Интегрирующее','Дифференцирующее','Усилительное', ...
    'Апериодическое I','Апериодическое II','Колебательное','Консервативное', ...
    'Инерционное интегрирующее','Реальное дифференцирующее','Форсирующее','Изодромное'};
labels = {'Исходные параметры','K увеличен вдвое','Постоянные времени удвоены'};
data = cell(11,3);
for mode = 1:3
    gain = K*(1+(mode==2));
    scale = 1+(mode==3);
    tau = T*scale;
    t2 = T2*scale;
    t1 = T1*scale;
    num = {gain,[gain 0],gain,gain,gain,gain,gain,gain,[gain 0],gain*[tau 1],gain*[tau 1]};
    den = {[1 0],1,1,[tau 1],[t2^2 2*t2 1],[t2^2 t1 1],[tau 0 1], ...
           [tau 1 0],[tau 1],1,[1 0]};
    for i = 1:11
        sys = tf(num{i},den{i});
        [re,im] = nyquist(sys,w);
        [mag,phase] = bode(sys,w);
        z = re(:)+1i*im(:);
        exact = polyval(num{i},1i*w)./polyval(den{i},1i*w);
        assert(max(abs(z-exact)./(1+abs(exact))) < 1e-8);
        assert(max(abs(mag(:).*exp(1i*pi/180*phase(:))-z)./(1+abs(z))) < 1e-8);
        phase = unwrap(angle(z))*180/pi;
        if i==7
            phase(w>1/sqrt(tau)) = -180;
        end
        values = [w real(z) imag(z) 20*log10(mag(:)) phase];
        if i==7
            split = find(w>1/sqrt(tau),1);
            values(split,2:5) = NaN;
        end
        data{i,mode} = values;
    end
end
styles = {'-','--',':'};
for first = [1 5 9]
    last = min(first+3,11);
    figure('Color','w');
    for i = first:last
        for col = 1:3
            subplot(last-first+1,3,3*(i-first)+col);
            hold on
            for mode = 1:3
                v = data{i,mode};
                if col==1
                    plot(v(:,2),v(:,3),styles{mode},'DisplayName',labels{mode});
                    if i==3
                        plot(v(1,2),0,'o','HandleVisibility','off');
                    end
                else
                    semilogx(v(:,1),v(:,col+2),styles{mode},'DisplayName',labels{mode});
                    set(gca,'XScale','log');
                end
            end
            title(names{i}); grid on
            if col==1
                xlabel('Re'); ylabel('Im');
            elseif col==2
                xlabel('ω, рад/с'); ylabel('L, дБ');
            else
                xlabel('ω, рад/с'); ylabel('φ, град');
            end
            if i==first && col==2
                legend('Location','best');
            end
        end
    end
end
end
