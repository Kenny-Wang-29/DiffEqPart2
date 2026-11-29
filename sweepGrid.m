function [freqs, gs] = sweepGrid(tableFreqs, tableGs, freqStep, extraFreqs)
% Creates the frequency/acceleration pairs to evaluate at. ExtraFreqs allows for more fine analysis near important points.

freqs = [];
gs = [];
for i = 1:length(tableFreqs) - 1
    f1 = tableFreqs(i);
    f2 = tableFreqs(i+1);
    if f2 == f1
        continue 
    end
    f = linspace(f1, f2, max(2, ceil((f2 - f1)/freqStep) + 1));
    freqs = [freqs, f]; 
    gs = [gs, tableGs(i) + (tableGs(i+1) - tableGs(i))*(f - f1)/(f2 - f1)];
end

extraFreqs = extraFreqs(extraFreqs >= min(tableFreqs) & extraFreqs <= max(tableFreqs));
extraFreqs = extraFreqs(:)';
extraGs = -Inf(size(extraFreqs));
for i = 1:length(tableFreqs) - 1
    f1 = tableFreqs(i);
    f2 = tableFreqs(i+1);
    if f2 > f1
        inSeg = extraFreqs >= f1 & extraFreqs <= f2;
        level = tableGs(i) + (tableGs(i+1) - tableGs(i))*(extraFreqs(inSeg) - f1)/(f2 - f1);
        extraGs(inSeg) = max(extraGs(inSeg), level);
    end
end
freqs = [freqs, extraFreqs];
gs = [gs, extraGs];

% Drop repeated (f, g) pairs from ends
[~, keep] = unique([freqs(:), gs(:)], 'rows', 'stable');

[freqs, order] = sort(freqs); % reordering everything by frequency
gs = gs(order);
end
