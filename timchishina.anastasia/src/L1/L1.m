clearvars
close all
clc

K0 = 2.8;
T = 0.6;
T1 = 0.6;
T2 = 0.5;
gains = K0*[1/2 1 2];

T1Aperiodic = 1.2;
assert(T1Aperiodic >= 2*T2 && T1 > 0 && T1 < 2*T2)

links = {
    'Идеальное интегрирующее',       1,      [1 0];
    'Идеальное дифференцирующее',    [1 0],  1;
    'Усилительное',                  1,      1;
    'Апериодическое 1-го порядка',   1,      [T 1];
    sprintf('Апериодическое 2-го порядка, T1 = %g', T1Aperiodic), ...
                                     1,      [T2^2 T1Aperiodic 1];
    sprintf('Колебательное, T1 = %g', T1), ...
                                     1,      [T2^2 T1 1];
    'Консервативное',                1,      [T 0 1];
    'Инерционное интегрирующее',     1,      [T 1 0];
    'Реальное дифференцирующее',     [1 0],  [T 1];
    'Форсирующее 1-го порядка',      [T 1],  1;
    'Изодромное',                    [T 1],  [1 0]
};

syms s t K
Ustep = laplace(heaviside(t), t, s);
Uimpulse = laplace(dirac(t), t, s);
time = (0:0.01:12)';
n = size(links, 1);
regular = cell(n, 2);
singular = cell(n, 2);
errors = zeros(n, 2);

fprintf('Входные сигналы: Uступ(s) = %s, Uимп(s) = %s\n', ...
    char(Ustep), char(Uimpulse));

for i = 1:n
    num = links{i, 2};
    den = links{i, 3};
    W = K*poly2sym(num, s)/poly2sym(den, s);
    Ystep = simplifyFraction(W*Ustep);
    Yimpulse = simplifyFraction(W*Uimpulse);

    fprintf('\n%02d. %s\nW(s) = %s\nYступ(s) = %s\nYимп(s) = %s\n', ...
        i, links{i, 1}, char(W), char(Ystep), char(Yimpulse));

    [regular{i, 1}, singular{i, 1}] = splitResponse(Ystep, s, t, K);
    [regular{i, 2}, singular{i, 2}] = splitResponse(Yimpulse, s, t, K);

    fprintf('h(t) = %s\nw(t) = %s\n', ...
        char(ilaplace(Ystep, s, t)), char(ilaplace(Yimpulse, s, t)));

    [stepModel, impulseModel] = finiteModels(K0*num, den);
    analyticStep = K0*sampleResponse(regular{i, 1}, time);
    analyticImpulse = K0*sampleResponse(regular{i, 2}, time);
    errors(i, 1) = max(abs(step(stepModel, time) - analyticStep));
    errors(i, 2) = max(abs(impulse(impulseModel, time) - analyticImpulse));

    fprintf('Расхождение с step/impulse: h = %.2e, w = %.2e\n', errors(i, :));
end

fprintf('\nНаибольшие расхождения: h = %.2e, w = %.2e\n', max(errors));

labels = {'h(t)', 'w(t)'};
for first = 1:3:n
    last = min(first + 2, n);
    fig = figure('Name', sprintf('Звенья %d–%d', first, last), ...
        'Color', 'w', 'Position', [100 80 1100 780]);
    layout = tiledlayout(fig, last-first+1, 2, 'TileSpacing', 'compact');

    for i = first:last
        for response = 1:2
            ax = nexttile(layout);
            ax.Toolbar.Visible = 'off';
            hold(ax, 'on')
            grid(ax, 'on')
            base = sampleResponse(regular{i, response}, time);

            for gain = gains
                plot(ax, time, gain*base, 'LineWidth', 1.2, ...
                    'DisplayName', sprintf('K = %g', gain));
            end

            title(ax, sprintf('%d. %s', i, links{i, 1}));

            if ~isempty(singular{i, response})
                xline(ax, 0, ':', 'HandleVisibility', 'off');
                label = subtitle(ax, singular{i, response});
                label.Interpreter = 'latex';
            end

            xlabel(ax, 't, с');
            ylabel(ax, labels{response});
            xlim(ax, [-0.15 time(end)]);

            if i == first && response == 1
                key = legend(ax, 'Orientation', 'horizontal');
                key.Layout.Tile = 'north';
            end
        end
    end

    exportgraphics(fig, sprintf('L1_links_%d-%d.png', first, last), 'Resolution', 200)
end

Tseries = T*[1/5 1/2 1 2 5];
fig = figure('Name', 'Звено №4. Влияние T', 'Color', 'w');
hold on
grid on
fprintf('\nЗвено №4. T, время достижения 63.2%% и время установления 2%% (с)\n');

for value = Tseries
    model = tf(K0, [value 1]);
    plot(time, step(model, time), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('T = %g с', value));
    fprintf('%8.3f %10.3f %10.3f\n', value, value, -value*log(0.02));
end

xlabel('t, с')
ylabel('h(t)')
legend('Location', 'southeast')
ax = gca;
ax.Toolbar.Visible = 'off';
exportgraphics(fig, 'L1_link4_T.png', 'Resolution', 200)

T1series = T1*[1 1/2 1/5 0];
longTime = (0:0.005:45)';
fig = figure('Name', 'Звено №6. Влияние T1', 'Color', 'w');
hold on
grid on
fprintf('\nЗвено №6. T1 (с), перерегулирование (%%), время установления 2%% (с)\n');

for value = T1series
    model = tf(K0, [T2^2 value 1]);
    y = step(model, longTime);
    plot(longTime, y, 'LineWidth', 1.3, ...
        'DisplayName', sprintf('T1 = %g с', value));

    overshoot = 100*(max(y)/K0 - 1);
    lastOutside = find(abs(y - K0) > 0.02*K0, 1, 'last');

    if value == 0
        settling = Inf;
    else
        assert(lastOutside < numel(longTime), 'Увеличьте время моделирования.')
        settling = longTime(lastOutside + 1);
    end

    fprintf('%8.3f %10.2f %12.3f\n', value, overshoot, settling);
end

yline(K0*[0.98 1.02], ':', 'HandleVisibility', 'off')
xlabel('t, с')
ylabel('h(t)')
legend('Location', 'northoutside', 'Orientation', 'horizontal')
ax = gca;
ax.Toolbar.Visible = 'off';
exportgraphics(fig, 'L1_link6_T1.png', 'Resolution', 200)

function [regular, marker] = splitResponse(Y, s, t, K)
    [num, den] = numden(subs(Y, K, 1));
    [quotient, remainder] = quorem(num, den, s);
    expression = ilaplace(remainder/den, s, t);
    expression = simplify(subs(expression, heaviside(t), 1));
    regular = matlabFunction(expression, 'Vars', {t});

    marker = '';
    if ~isequal(quotient, sym(0))
        singularPart = ilaplace(K*quotient, s, t);
        marker = ['$t=0:\quad ' latex(singularPart) '$'];
    end
end

function y = sampleResponse(evaluate, time)
    y = real(evaluate(time));
    if isscalar(y)
        y = repmat(y, size(time));
    end
    y = y(:);
end

function [stepModel, impulseModel] = finiteModels(num, den)
    if numel(num) < numel(den)
        stepModel = tf(num, den);
        impulseModel = stepModel;
        return
    end

    [quotient, remainder] = deconv(num, den);
    if all(remainder == 0)
        impulseModel = tf(0);
    else
        impulseModel = tf(remainder, den);
    end
    stepModel = impulseModel + quotient(end);
end
