function g = g1(u)
% G1  Horizontal metric factor g1(u) = we(u) ./ (c(u) + eps)
%
% Input:
%   u - input vector (row or column)
%
% Output:
%   g - column vector g1(u)

% Make u a column vector
u = u(:);

% g1(u)
g = we(u);

% Return a column vector
g = g(:);
    
end

