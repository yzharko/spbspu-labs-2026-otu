function data = L4(draw)
if nargin == 0, draw = true; end
if exist('OCTAVE_VERSION','builtin'), pkg load control; end
D = [.1 .1 1 1]; Dc = D; Dc(end) = Dc(end)+1;
W = tf(1,D); closed = feedback(W,1);
data.rootsOpen = roots(D); data.rootsClosed = roots(Dc);
for j = 1:2
    if j == 1, a = D; else, a = Dc; end
    H = [a(2) a(4) 0; a(1) a(3) 0; 0 a(2) a(4)];
    for k = 1:3
        data.minors(j,k) = det(H(1:k,1:k));
    end
end
p = sqrt(10); radius = 0.02;
arc = radius*exp(1i*linspace(-pi/2,pi/2,501));
path = [1i*linspace(-100,-p-radius,5000), -1i*p+arc, ...
        1i*linspace(-p+radius,p-radius,10001), 1i*p+arc, ...
        1i*linspace(p+radius,100,5000), ...
        100*exp(1i*linspace(pi/2,-pi/2,501))]; % обход полюсов
data.contour = 1./polyval(D,path);
angleChange = unwrap(angle(1+data.contour));
data.clockwise = round((angleChange(1)-angleChange(end))/(2*pi));
assert(data.clockwise == sum(real(data.rootsClosed)>0));
data.omega = linspace(0,10,2001);
data.mikhailov = polyval(Dc,1i*data.omega);
data.t = (0:.01:25)';
data.open = step(W,data.t); data.closed = step(closed,data.t);
disp(data.minors); disp(data.rootsClosed); disp(data.clockwise);
if draw
    figure; nyquist(W); grid on; title('Разомкнутая система');
    figure; plot(real(data.contour),imag(data.contour)); hold on
    plot(-1,0,'rx'); grid on; xlabel('Re W'); ylabel('Im W');
    title('Полный контур с обходами полюсов');
    figure; plot(real(data.mikhailov),imag(data.mikhailov)); grid on
    xlabel('Re D'); ylabel('Im D'); title('Годограф Михайлова');
    figure; subplot(2,1,1); plot(data.t,data.open); grid on
    ylabel('h разомкнутой'); xlabel('t, с');
    subplot(2,1,2); plot(data.t,data.closed); grid on
    ylabel('h замкнутой'); xlabel('t, с');
end
end