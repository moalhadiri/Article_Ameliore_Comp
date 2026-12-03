function K = kh(u)
% K(h): hydraulic conductivity, van Genuchten-Mualem
% Input:
%   u: matric potential h (m or cm), negative in the unsaturated zone
% Output:
%   K: hydraulic conductivity
%
% Formula:
%   Se(h) = (1 + (alpha * |h|)^n)^(-m)          if h < 0
%   K = Ks * Se^L * (1 - (1 - Se^(1/m))^m )^2   if h < 0
%   K = Ks                                      if h >= 0
%
% -------------------------------------------------------------------------

% Model parameters
 [Theta_SL,e_SL,Theta_AE,e_AE,Theta_LM,e_LM, Theta_MS,e_MS, ...
           alpha,Kr,K0,theta_r,theta_s, n,m,Ks] = parametre();
% Mualem exponent
L = 0.5;

% Make the input a column vector
u = u(:);

% === Effective saturation Se(h) ===
Se = ones(size(u));                  % default: saturated
I = (u < 0);                         % unsaturated nodes
Se(I) = (1 + (alpha * abs(u(I))).^n).^(-m);

% Physical bounds
Se = max(0, min(1, Se));

% Small numerical margin
epsSe = 1e-8;
Se = min(max(Se, epsSe), 1 - epsSe);

% === K(h), van Genuchten-Mualem ===
K_unsat = Ks .* (Se).^L .* (1 - (1 - Se.^(1/m)).^m ).^2;

% === h >= 0: saturated ===
K = K_unsat;
K(u >= 0) = Ks;

% Return a column vector
K = K(:);

end

