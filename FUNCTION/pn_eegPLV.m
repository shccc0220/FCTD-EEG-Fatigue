function plv = pn_eegPLV(eegData)
%PN_EEGPLV Compute a phase-locking-value connectivity matrix.
%   EEGDATA is channel x time. The output is channel x channel.

filteredData = eegData - mean(eegData, 2);
numChannels = size(filteredData, 1);

phaseData = zeros(size(filteredData));
for ch = 1:numChannels
    analytic_sig = hilbert(filteredData(ch, :));
    phaseData(ch, :) = angle(analytic_sig);
end

plv = zeros(numChannels, numChannels);
for ch1 = 1:numChannels-1
    for ch2 = ch1+1:numChannels
        phase_diff = phaseData(ch1, :) - phaseData(ch2, :);
        plv(ch1, ch2) = abs(mean(exp(1i * phase_diff)));
    end
end

plv = plv + plv' + eye(numChannels);
end
