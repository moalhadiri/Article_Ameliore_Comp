function g = gz(u)
% GZ  Vertical gravity factor
% Input:
%       u  - points where the function is evaluated (scalar or vector)
% Output:
%       g  - gravity factor g(u)

er = 0.32;
g = (1+er)./we(u);

