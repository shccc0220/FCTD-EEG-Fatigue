function Causnet_all = LiangMulti(data)
%LIANGMULTI Compute pairwise Liang-Kleeman information-flow connectivity.
%   DATA is time x channel. Entry (i,j) stores information flow from
%   channel j to channel i, following multi_causality_est().

numChannel = size(data, 2);
Causnet_all = zeros(numChannel, numChannel);
data = data - mean(data, 1);

for i = 1:numChannel
    for j = 1:numChannel
        if i ~= j
            xx = data(:, [i, j]);
            cc = multi_causality_est(xx, 1);
            cc(isnan(cc)) = 0;
            Causnet_all(i, j) = cc;
        end
    end
end
end
