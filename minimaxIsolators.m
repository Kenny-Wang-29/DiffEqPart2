function result = minimaxIsolators(kIsolator, dampingRatio, config)
nMin = ceil(config.m*max(abs(config.qsAxialGs))*config.g/(kIsolator*config.maxDeflection)); % fewest isolators for quasi-static load
nSplit = ceil(config.m*(2*pi*config.fnSplitHz)^2/kIsolator); % fewest isolators with fn >= fnSplitHz
nCross = ceil(config.m*(2*pi*100)^2/kIsolator); % fewest isolators with fn >= 100 Hz (max experienced frequency)


low = sweepToMinimum(nMin, nSplit - 1);
high = sweepToMinimum(nSplit, nCross);

result.low = low;
result.high = high;
if high.peakAccelG < low.peakAccelG
    result.sweep = high;
else
    result.sweep = low;
end
result.nIsolators = result.sweep.n;
result.nMin = nMin;
result.nSplit = nSplit;

    function best = sweepToMinimum(nStart, nEnd)
        relTol = 1e-9; % there's rounding issues for discrete calculations, add a bit of tolerance
        best = [];
        dropped = false;
        for n = nStart:nEnd
            s = steadyStateSweep(n, kIsolator, dampingRatio, config);
            if s.worstZ > config.maxDeflection % check deflection, skip if it doesn't pass
                continue
            end
            if isempty(best) % first entry
                best = s; 
            elseif s.peakAccelG > best.peakAccelG*(1 + relTol) % check if rising (minimum has passed)
                break
            elseif s.peakAccelG < best.peakAccelG*(1 - relTol) % check if dropping
                best = s;
            end
        end
    end
end

function sweep = steadyStateSweep(n, kIsolator, dampingRatio, config)
z = @(A, w, wn, zeta) (-A./wn.^2)./sqrt((1 - (w./wn).^2).^2 + (2*zeta.*w./wn).^2);
phi = @(w, wn, zeta) atan2(-2*zeta.*w.*wn, wn.^2 - w.^2);
zAmp = @(A, w, wn, zeta) abs(z(A, w, wn, zeta));
accelAmp = @(A, w, wn, zeta) accelAmplitude(A, w, z(A, w, wn, zeta), phi(w, wn, zeta));

function amp = accelAmplitude(A, w, Z, phi) % 
amp = sqrt((A - w.^2.*Z.*cos(phi)).^2 + (w.^2.*Z.*sin(phi)).^2);
end

sweep.n = n;
sweep.natFreqHz = sqrt(n*kIsolator/config.m)/(2*pi);

rPeak = sqrt(sqrt(1 + 8*dampingRatio^2) - 1)/(2*dampingRatio); % exact acceleration resonance
rZPeak = sqrt(max(1 - 2*dampingRatio^2, 0)); % exact deflection resonance
[sweep.freqs, inputG] = sweepGrid(config.sweepFreqs, config.sweepGs, ...
    config.freqStep, sweep.natFreqHz*[linspace(0.85, 1.15, 301), rPeak, rZPeak]); % tightens up the sweep around resonance
w = 2*pi*sweep.freqs;
wn = 2*pi*sweep.natFreqHz*ones(size(w));
sweep.maxAccelG = accelAmp(inputG*config.g, w, wn, dampingRatio)/config.g;
sweep.maxZ = max(zAmp(inputG*config.g, w, wn, dampingRatio));
sweep.worstZ = max(abs(config.qsAxialGs))*config.g/(2*pi*sweep.natFreqHz)^2 + sweep.maxZ;

[sweep.peakAccelG, iPeak] = max(sweep.maxAccelG);
sweep.peakFreqHz = sweep.freqs(iPeak);
end
