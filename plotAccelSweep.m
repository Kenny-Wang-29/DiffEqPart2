function plotAccelSweep(results, names, config, bestIndex)
[envFreqs, envGs] = sweepGrid(config.sweepFreqs, config.sweepGs, config.freqStep, []);
frequencyBand = [0, 100];

%% Every isolator
figure(1);
theme("light");
tiledlayout(2, 1);
title('Harmonic Acceleration Across Frequencies');
parts = {'low', 'high'};
partTitles = {'First minimum: natural frequency below 35 Hz', 'Second minimum: natural frequency above 35 Hz'};
for p = 1:2
    nexttile;
    hold on;
    plot(envFreqs, envGs, ':', 'Color', 'k', 'LineWidth', 1.5, 'DisplayName', 'Input sweep level');
    for n = 1:6
        s = results(n).(parts{p});
        plot(s.freqs, s.maxAccelG, 'LineWidth', 1.5, 'DisplayName', sprintf('%d x %s', s.n, names{n}));
    end
    hold off;
    xlabel('Frequency (Hz)');
    ylabel('Max Axial Harmonic Accel. (g)');
    title(partTitles{p});
    legend('Location', 'eastoutside');
    xlim(frequencyBand);
    grid on;
end

%% Best isolator
figure(2);
theme("light");
r = results(bestIndex);
hold on;
plot(envFreqs, envGs, ':', 'LineWidth', 1.5, 'DisplayName', 'Input sweep level');
for p = 1:2
    s = r.(parts{p});
    plot(s.freqs, s.maxAccelG, '-', 'LineWidth', 2, 'DisplayName', sprintf('%d isolators', s.n));
end
hold off;
xlabel('Frequency (Hz)');
ylabel('Max Axial Harmonic Acceleration (g)');
title('First vs. Second Minimum');
legend('Location', 'southoutside');
xlim(frequencyBand);
grid on;
end
