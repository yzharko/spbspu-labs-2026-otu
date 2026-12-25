clear; clc; close all

K = 2;
T = 0.5;
T1 = 0.5;
T2 = 0.4;
T1_5 = 1.0;
omega = logspace(-2, 2, 600);
gains = [1 K 4];
factors = [0.5 1 2];

names = {'Идеальное интегрирующее', 'Идеальное дифференцирующее', ...
    'Усилительное', 'Апериодическое первого порядка', ...
    'Апериодическое второго порядка', 'Колебательное', 'Консервативное', ...
    'Инерционное интегрирующее', 'Реальное дифференцирующее', ...
    'Форсирующее первого порядка', 'Изодромное'};

[num, den] = coefficients(K, T, T1, T2, T1_5);
for i = 1:11
    model = tf(num{i}, den{i});
    ranges = {omega};
    if i == 7
        pole_frequency = 1/sqrt(T);
        ranges = {logspace(-2, log10(0.999*pole_frequency), 350), ...
            logspace(log10(1.001*pole_frequency), 2, 350)};
    end

    figure('Name', sprintf('%d. %s', i, names{i}), 'Color', 'w');
    for j = 1:6
        subplot(2, 3, j);
        hold on; grid on
    end

    error_bode = 0;
    error_nyquist = 0;
    for k = 1:numel(ranges)
        w = ranges{k};
        jw = 1i*w;
        exact = polyval(num{i}, jw)./polyval(den{i}, jw);
        [re, im] = nyquist(model, w);
        [mag, phase] = bode(model, w);
        nyq = squeeze(re) + 1i*squeeze(im);
        bode_response = squeeze(mag).*exp(1i*pi/180*squeeze(phase));
        error_nyquist = max(error_nyquist, max(abs(nyq(:)-exact(:))./(1+abs(exact(:)))));
        error_bode = max(error_bode, max(abs(bode_response(:)-exact(:))./(1+abs(exact(:)))));

        subplot(2, 3, 1);
        plot(real(nyq), imag(nyq), 'b-', real(nyq), -imag(nyq), 'b--');
        title('АФЧХ'); xlabel('Re W(j\omega)'); ylabel('Im W(j\omega)');

        subplot(2, 3, 2);
        semilogx(w, 20*log10(squeeze(mag)), 'b-');
        title('ЛАЧХ'); xlabel('\omega, рад/с'); ylabel('дБ');

        if i == 7
            phase = -180*(w > pole_frequency);
        end
        subplot(2, 3, 3);
        semilogx(w, squeeze(phase), 'b-');
        title('ЛФЧХ'); xlabel('\omega, рад/с'); ylabel('градусы');
    end
    fprintf('%2d. %s: bode %.3g, nyquist %.3g\n', ...
        i, names{i}, error_bode, error_nyquist);
    assert(max(error_bode, error_nyquist) < 1e-8, 'Проверьте звено № %d.', i);

    for gain = gains
        response = response_at(num{i}, den{i}, omega)*(gain/K);
        subplot(2, 3, 4);
        semilogx(omega, 20*log10(abs(response)), 'DisplayName', sprintf('K = %g',gain));
    end
    subplot(2, 3, 4);
    title('Влияние K на ЛАЧХ'); xlabel('\omega, рад/с'); ylabel('дБ');
    legend('Location', 'best');

    for factor = factors
        [test_num, test_den] = coefficients(K, T*factor, T1*factor, T2*factor, T1_5*factor);
        response = response_at(test_num{i}, test_den{i}, omega);
        label = sprintf('Множитель времени %g', factor);
        subplot(2, 3, 5);
        semilogx(omega, 20*log10(abs(response)), 'DisplayName', label);
        subplot(2, 3, 6);
        semilogx(omega, 180/pi*angle(response), 'DisplayName', label);
    end
    subplot(2, 3, 5);
    title('Влияние постоянных времени'); xlabel('\omega, рад/с'); ylabel('дБ');
    legend('Location', 'best');
    subplot(2, 3, 6);
    title('Влияние постоянных времени'); xlabel('\omega, рад/с'); ylabel('градусы');
    legend('Location', 'best');

    for j = 2:6
        ax = subplot(2, 3, j);
        set(ax, 'XScale', 'log');
    end
    sgtitle(names{i});
end

function [num, den] = coefficients(K, T, T1, T2, T1_5)
    num = {K, [K 0], K, K, K, K, K, K, [K 0], K*[T 1], K*[T 1]};
    den = {[1 0], 1, 1, [T 1], [T2^2 T1_5 1], [T2^2 T1 1], ...
        [T 0 1], [T 1 0], [T 1], 1, [1 0]};
end

function result = response_at(num, den, omega)
    jw = 1i*omega;
    result = polyval(num, jw)./polyval(den, jw);
    if numel(den) == 3 && den(2) == 0
        pole_frequency = 1/sqrt(den(1));
        result(abs(log(omega/pole_frequency)) < 0.025) = NaN;
        above = omega > pole_frequency & ~isnan(result);
        result(above) = abs(result(above)).*exp(-1i*pi);
    end
end
