clear;
clc;
close all;

K = 1.2;
T = 0.3;
T1 = 0.5;
T2 = 0.6;
T2a = 0.1;

linkNames = [
    "Интегрирующее"
    "Дифференцирующее"
    "Усилительное"
    "Апериодическое 1-го порядка"
    "Апериодическое 2-го порядка"
    "Колебательное"
    "Консервативное"
    "Инерционное интегрирующее"
    "Реальное дифференцирующее"
    "Форсирующее 1-го порядка"
    "Изодромное"
];

multipliers = [0.2, 0.5, 1, 2, 5];
sweepNames = ["K", "T"];
gains = [K * multipliers; K * ones(size(multipliers))];
times = [T * ones(size(multipliers)); T * multipliers];

models = cell(numel(linkNames), numel(multipliers), numel(sweepNames));
for sweep = 1:numel(sweepNames)
    for variant = 1:numel(multipliers)
        models(:, variant, sweep) = linkModels(gains(sweep, variant), ...
            times(sweep, variant), T1, T2, T2a);
    end
end

palette = [25 95 160; 55 117 131; 119 106 100; 181 86 67; 211 38 43] / 255;
set(groot, 'defaultAxesColorOrder', palette);

responseNames = ["АФЧХ", "ЛАЧХ", "ЛФЧХ"];
responsePlots = {@nyquist, @bodemag, @phaseOnly};
linksPerWindow = 4;

for response = 1:numel(responseNames)
    drawResponse = responsePlots{response};
    for sweep = 1:numel(sweepNames)
        for firstLink = 1:linksPerWindow:numel(linkNames)
            lastLink = min(firstLink + linksPerWindow - 1, numel(linkNames));
            figureName = sprintf('%s-%s %d-%d', responseNames(response), ...
                sweepNames(sweep), firstLink, lastLink);
            window = figure('Name', figureName);
            tiles = tiledlayout(window, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

            for link = firstLink:lastLink
                nexttile(tiles);
                variants = models(link, :, sweep);
                drawResponse(variants{:});
                grid on;
                title(linkNames(link));
            end
        end
    end
end

function models = linkModels(gain, time, T1, T2, T2a)
    models = {
        tf(gain, [1 0])
        tf([gain 0], 1)
        tf(gain, 1)
        tf(gain, [time 1])
        tf(gain, [T2a^2 T1 1])
        tf(gain, [T2^2 T1 1])
        tf(gain, [time 0 1])
        tf(gain, [time 1 0])
        tf([gain 0], [time 1])
        tf(gain * [time 1], 1)
        tf(gain * [time 1], [1 0])
    };
end

function phaseOnly(varargin)
    chart = bodeplot(varargin{:});
    chart.MagnitudeVisible = "off";
end
