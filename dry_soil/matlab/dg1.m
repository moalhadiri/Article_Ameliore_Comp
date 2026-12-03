function g = dg1(u)
% Input:
%   u - input vector
%
% Output:
%   g - column vector, derivative dg1/du



% u is a column vector
u = u(:);

% Derivative:
g = wep(u);

% Return a column vector
g = g(:);
