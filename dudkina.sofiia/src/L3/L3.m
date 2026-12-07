K = 1.0;
T = 0.2;
T1 = 0.4;
T2 = 0.5;
T1ap = 1.2;

s = tf('s');

W1  = K/s;                        % Интегрирующее
W2  = K*s;                        % Дифференцирующее
W3  = tf(K);                      % Усилительное
W4  = K/(T*s + 1);                % Апериодическое 1-го порядка
W5  = K/(T2^2*s^2 + T1ap*s + 1);  % Апериодическое 2-го порядка
W6  = K/(T2^2*s^2 + T1*s + 1);    % Колебательное
W7  = K/(T*s^2 + 1);              % Консервативное
W8  = K/(s*(T*s + 1));            % Инерционное интегрирующее
W9  = K*s/(T*s + 1);              % Реальное дифференцирующее
W10 = K*(T*s + 1);                % Форсирующее 1-го порядка
W11 = K*(T*s + 1)/s;              % Изодромное

w = logspace(-2, 2, 1401);

sheet = newSheet('Звенья 1 и 2');
plotResponse(sheet, 1, W1, w, '1. Интегрирующее');
plotResponse(sheet, 3, W2, w, '2. Дифференцирующее');

sheet = newSheet('Звенья 3 и 4');
plotResponse(sheet, 1, W3, w, '3. Усилительное', 'bo');
plotResponse(sheet, 3, W4, w, '4. Апериодическое 1-го порядка');

sheet = newSheet('Звенья 5 и 6');
plotResponse(sheet, 1, W5, w, '5. Апериодическое 2-го порядка');
plotResponse(sheet, 3, W6, w, '6. Колебательное');

w0 = 1/sqrt(T);
wBelow = logspace(-2, log10(w0*(1-1e-4)), 801);
wAbove = logspace(log10(w0*(1+1e-4)), 2, 801);

sheet = newSheet('Консервативное звено');
plotResponse(sheet, 1, W7, wBelow, '7. Консервативное (ниже ω₀)');
plotResponse(sheet, 3, W7, wAbove, '7. Консервативное (выше ω₀)');

sheet = newSheet('ЛР №3. Звенья 8 и 9');
plotResponse(sheet, 1, W8, w, '8. Инерционное интегрирующее');
plotResponse(sheet, 3, W9, w, '9. Реальное дифференцирующее');

sheet = newSheet('Звенья 10 и 11');
plotResponse(sheet, 1, W10, w, '10. Форсирующее 1-го порядка');
plotResponse(sheet, 3, W11, w, '11. Изодромное');

W = {W1, W2, W3, W4, W5, W6, W7, W8, W9, W10, W11};
fprintf('№       Re W        Im W      L, дБ    Фаза, град. (omega = 1)\n');
for i = 1:numel(W)
    z = evalfr(W{i}, 1i);
    amplitudeDb = 20*log10(abs(z));
    phaseDeg = angle(z)*180/pi;
    fprintf('%2d %11.5f %11.5f %10.5f %13.5f\n', ...
        i, real(z), imag(z), amplitudeDb, phaseDeg);
end

function sheet = newSheet(name)
    window = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', ...
        'Units', 'normalized', 'Position', [.06 .10 .88 .78]);
    sheet = tiledlayout(window, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function plotResponse(sheet, leftTile, W, w, label, marker)
    nyquistOpts = nyquistoptions;
    nyquistOpts.Grid = 'on';
    if nargin == 6
        afch = nyquistplot(sheet, W, marker, w([1 end]), nyquistOpts);
    else
        afch = nyquistplot(sheet, W, w, nyquistOpts);
    end
    afch.Layout.Tile = leftTile;
    afch.Title.String = ['АФЧХ. ' label];

    bodeOpts = bodeoptions;
    bodeOpts.Grid = 'on';
    bodeOpts.FreqScale = 'log';
    bodeOpts.MagUnits = 'dB';
    bodeOpts.PhaseUnits = 'deg';
    lch = bodeplot(sheet, W, w, bodeOpts);
    lch.Layout.Tile = leftTile + 1;
    lch.Title.String = ['ЛАЧХ и ЛФЧХ. ' label];
end
