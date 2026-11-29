%% Project Part 2 Code
clear;close all;clc;

%% Isolator data
% name, single isolator stiffness (lbf/in), structural damping
isolators = {
    'UniFlex 1000',  1100, 11;
    'UniFlex 3000',  3600, 17;
    'UniFlex 6500',  7800, 18;
    'OmniFlex 1000', 1300, 16;
    'OmniFlex 3000', 4200, 28;
    'OmniFlex 5000', 6900, 27;
};

%% Config data
% Imperial units throughout: length in in, force in lbf, mass in lbf*s^2/in (slinch), time in s
config.g = 386.088; % in/s^2 grav accel
config.m = 6430/175.126835; % slinch mass of payload, 6430 kg from project requirements (above threshold for F9/FH)
config.maxDeflection = 0.5; % in

% Frequency sweep config
config.freqStep = 1; % Hz
config.fnSplitHz = 35; % Hz (refer to report for logic)

% Frequency loads, acceleration envelope is linear between points
config.sweepFreqs = [5, 20, 35, 35, 75, 85, 100]; % Hz
config.sweepGs = [.5, .8, .8, .6, .6, .9, .9]; % g

% Quasi-static loads
qsAxialTable = [6.0, 4.0, 3.5, -1.5, -1.5, -2.0, -2.0, -1.5, -1.5, 3.5, 4.0 ,6.0, 6.0]; % g, Positive is compression, load factors include gravity

config.qsAxialGs = [min(qsAxialTable), max(qsAxialTable)]; % g

%% Isolator Sweeps
for n = 1:6
    dampingRatio = isolators{n,3}/200; % damping ratio given to be Structural Damping/200
    springConstant = isolators{n,2}; % for readability
    r(n) = minimaxIsolators(springConstant, dampingRatio, config);
end

%% Analysis/Documentation/Results
s = [r.sweep]; % better of the two minima for each isolator
[nLow, fnLow, peakLow, nHigh, fnHigh, peakHigh] = deal(NaN(6, 1));
for q = 1:6
        [nLow(q), fnLow(q), peakLow(q)] = deal(r(q).low.n, r(q).low.natFreqHz, r(q).low.peakAccelG);

        [nHigh(q), fnHigh(q), peakHigh(q)] = deal(r(q).high.n, r(q).high.natFreqHz, r(q).high.peakAccelG);
end
comparison = table([isolators{:,2}]', [isolators{:,3}]', [r.nMin]', nLow, fnLow, peakLow, [r.nSplit]', nHigh, fnHigh, peakHigh, 'RowNames', isolators(:,1), 'VariableNames', {'k_lbf_per_in', 'Damping_pctStruct', 'N_QuasiStatic', 'N_Low', 'NatFreq_Low_Hz', 'PeakAccel_Low_g', 'N_Split', 'N_High', 'NatFreq_High_Hz', 'PeakAccel_High_g'});
disp(comparison);

bestLow = find(peakLow == min(peakLow), 1);
bestHigh = find(peakHigh == min(peakHigh), 1);
best = find([s.peakAccelG] == min([s.peakAccelG]), 1);

%% Plots
plotAccelSweep(r, isolators(:,1), config, best);

% Quasi-static + harmonic deflection and force for chosen config
plotCombinedLoads(r(bestLow).low, isolators{bestLow,2}, isolators{bestLow,1}, config);
