function g = dg2(u)
% DG2  Derivative of g2(u)
% Input:
%       u  - points where the derivative is evaluated (scalar or vector)
% Output:
%       g  - derivative g'(u)
g = dg1(u).*gz(u) + g1(u).*dgz(u);


