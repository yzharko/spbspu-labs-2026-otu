function result = L4()
D = [2 3 3 0.5 0.5 1];
Dc = D;
Dc(end) = D(end)+10;
openLoop = tf(10,D);
closedLoop = feedback(openLoop,1);
result.hurwitz = [minors(D); minors(Dc)];
result.poles = [roots(D),roots(Dc)];
disp(result.hurwitz);
disp(result.poles);

w = [0 linspace(0.0005,4,8000) logspace(log10(4.01),3,2500)];
[re,im] = nyquist(openLoop,w(2:end));
z = [dcgain(openLoop); re(:)+1i*im(:)];
assert(max(abs(z-10./polyval(D,1i*w(:))))<1e-8);
contour = [conj(flipud(z)); z(2:end); conj(z(end))];
p = sum(real(result.poles(:,1))>0);
n = round(sum(angle((1+contour(2:end))./(1+contour(1:end-1))))/(2*pi));
fprintf('Найквист: P = %d, N против часовой = %d, Z = %d\n',p,n,p-n);
assert(p-n==sum(real(result.poles(:,2))>0));
result.nyquist = [real(contour),imag(contour)];
figure('Color','w');
plot(real(contour),imag(contour),'-',-1,0,'rx');
grid on
xlabel('Re W(jω)'); ylabel('Im W(jω)');
title('Годограф Найквиста');

d = polyval(Dc,1i*w(:));
phase = unwrap(angle(d));
fprintf('Приращение аргумента Михайлова: %.3f°\n',phase(end)*180/pi);
result.mikhailov = [w(:),real(d),imag(d),phase];
figure('Color','w');
plot(real(d(w<=1.8)),imag(d(w<=1.8)),11,0,'go');
grid on
xlabel('Re Dз(jω)'); ylabel('Im Dз(jω)');
title('Кривая Михайлова, начальный участок');

t = (0:0.01:10)';
yOpen = step(openLoop,t);
yClosed = step(closedLoop,t);
result.steps = [t,yOpen(:),yClosed(:)];
figure('Color','w');
subplot(2,1,1);
plot(t,yOpen); grid on
title('Разомкнутая система'); xlabel('t, с'); ylabel('y(t)');
subplot(2,1,2);
plot(t,yClosed); grid on
title('Замкнутая система'); xlabel('t, с'); ylabel('y(t)');
end

function values = minors(coefs)
order = numel(coefs)-1;
H = zeros(order);
for i = 1:order
    for j = 1:order
        k = 2*j-i+1;
        if k>=1 && k<=numel(coefs)
            H(i,j) = coefs(k);
        end
    end
end
values = zeros(1,order);
for k = 1:order
    values(k) = det(H(1:k,1:k));
end
end

