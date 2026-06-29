function core = tucker_core(X, factors)
%TUCKER_CORE Project an array onto a set of Tucker factor matrices.
%   CORE = TUCKER_CORE(X, FACTORS) multiplies X by the transpose of each
%   factor matrix along the corresponding mode. FACTORS is a cell array
%   such as {U_frequency, U_channel_1, U_channel_2}.

core = X;
for mode = 1:numel(factors)
    core = nmodeproduct(core, factors{mode}', mode);
end
end

function Y = nmodeproduct(X, U, mode)
order = [mode, 1:mode-1, mode+1:ndims(X)];
Xp = permute(X, order);

sizeXp = size(Xp);
Xp = reshape(double(Xp), sizeXp(1), []);
Yp = U * Xp;

sizeYp = [size(U, 1), sizeXp(2:end)];
Yp = reshape(Yp, sizeYp);
Y = ipermute(Yp, order);
end
