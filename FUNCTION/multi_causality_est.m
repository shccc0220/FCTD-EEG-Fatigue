function [T21, err90, err95, err99] = multi_causality_est(xx, np)
%MULTI_CAUSALITY_EST Estimate Liang-Kleeman information flow.
%
%   T21 is the information transfer from X2 to X1. The input XX stores time
%   series as columns, with X1 and X2 in the first two columns. DT is fixed
%   at 1, and NP is the time advance for Euler forward differencing.
%
%   References:
%   X.S. Liang, Phys. Rev. E 90, 052150, 2014.
%   X.S. Liang, Phys. Rev. E 92, 022126, 2015.
%   X.S. Liang, Phys. Rev. E 94, 052201, 2016.

dt = 1;
[nm, M] = size(xx);

dx1(:, 1) = (xx(1+np:nm, 1) - xx(1:nm-np, 1)) / (np * dt);
x(:, 1:M) = xx(1:nm-np, 1:M);

N = nm - np;
C = cov(x);

dC = zeros(M, 1);
for k = 1:M
    dC(k, 1) = sum((x(:, k) - mean(x(:, k))) .* (dx1 - mean(dx1)));
end
dC = dC / (N - 1);

a1n = C \ dC;
a12 = a1n(2, 1);

T21 = C(1, 2) / C(1, 1) * a12;

f1 = mean(dx1);
for k = 1:M
    f1 = f1 - a1n(k, 1) * mean(x(:, k));
end

R1 = dx1 - f1;
for k = 1:M
    R1 = R1 - a1n(k, 1) * x(:, k);
end

Q1 = sum(R1 .* R1);
b1 = sqrt(Q1 * dt / N);

NI = zeros(M + 2, M + 2);
NI(1, 1) = N * dt / b1 / b1;
NI(M+2, M+2) = 3 * dt / b1^4 * sum(R1 .* R1) - N / b1 / b1;

for k = 1:M
    NI(1, k+1) = dt / b1 / b1 * sum(x(:, k));
end
NI(1, M+2) = 2 * dt / b1^3 * sum(R1);

for k = 1:M
    for j = 1:M
        NI(j+1, k+1) = dt / b1 / b1 * sum(x(:, j) .* x(:, k));
    end
end

for k = 1:M
    NI(k+1, M+2) = 2 * dt / b1^3 * sum(R1 .* x(:, k));
end

for j = 1:M+2
    for k = 1:j
        NI(j, k) = NI(k, j);
    end
end

invNI = inv(NI);
var_a12 = invNI(3, 3);
var_T21 = (C(1, 2) / C(1, 1))^2 * var_a12;

z90 = 1.65;
z95 = 1.96;
z99 = 2.56;

err90 = sqrt(var_T21) * z90;
err95 = sqrt(var_T21) * z95;
err99 = sqrt(var_T21) * z99;
end
