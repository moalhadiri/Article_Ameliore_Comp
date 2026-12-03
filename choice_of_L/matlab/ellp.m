function g=ellp(u)
% ELLP  Derivative of ell(u) = kappa(u)*gz(u)^2.
g=khp(u).*gz(u).*gz(u)  +2.*kh(u).*dgz(u).*gz(u);

% 
% 
% 
% 
% 
% 
% 
% 
% 
% 
% 