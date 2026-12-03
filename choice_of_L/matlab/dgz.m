function g = dgz(u)
% DGZ  Derivative of the vertical gravity factor
% Input:
%       u  - points where the derivative is evaluated (scalar or vector)
% Output:
%       g  - derivative g'(u)

% Note:
%       er   - constant coefficient (reference void ratio)
%       eps1 - small regularization to avoid dividing by zero
er   = 0.32;
eps1 = 1e-8;
   g = -((1+er).*wep(u))./(we(u)+eps1).^2;

