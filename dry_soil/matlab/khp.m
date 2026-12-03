function Kp = khp(u)
% KHP  Derivative dK/dh of the hydraulic conductivity (u = h, matric head)
% Mualem-van Genuchten model:
%   Se(h) = (1 + (alpha*|h|)^n)^(-m) for h < 0;  Se = 1 for h >= 0
%   K(h)  = Ks * Se^L * ( 1 - (1 - Se^(1/m))^m )^2
%   K'(h) = Ks * dSe/dh * [ L*Se^(L-1)*s^2 + 2*Se^L*s*(1 - Se^(1/m))^(m-1)*Se^(1/m - 1) ]
%           with s = 1 - (1 - Se^(1/m))^m
%
% Parameters (from parametre())
[Theta_SL,e_SL,Theta_AE,e_AE,Theta_LM,e_LM, Theta_MS,e_MS, ...
           alpha,Kr,K0,theta_r,theta_s, n,m,Ks] = parametre();

% Mualem exponent
L = 0.5;

% Column vector
u = u(:);

% === Effective saturation Se(h) ===
Se = ones(size(u));                 % saturated by default (h >= 0)
I  = (u < 0);                       % unsaturated zone

Se(I) = (1 + (alpha*abs(u(I))).^n).^(-m);

% Bounds and numerical margin
epsSe = 1e-8;
Se = min(max(Se, epsSe), 1 - epsSe);

% === dSe/dh ===
dSe_du = zeros(size(u));
% For h < 0: dSe/dh = m*n*alpha^n*|h|^(n-1) * (1 + (alpha|h|)^n)^(-m-1)
if any(I)
    absuI   = abs(u(I));
    X       = (alpha*absuI).^n;
    dSe_du(I) = m.*n.*(alpha.^n) .* (absuI.^(n-1)) .* (1 + X).^(-m-1);
end
% For h >= 0: dSe/dh = 0 (Se = 1)

% === Auxiliary terms ===
Se_pow         = Se.^(1./m);           % Se^{1/m}
one_minus_Sep  = 1 - Se_pow;           % 1 - Se^{1/m}
r              = one_minus_Sep.^m;     % r(Se) = (1 - Se^{1/m})^m
s              = 1 - r;                % s(Se)
r_pow_m1       = one_minus_Sep.^(m-1); % (1 - Se^{1/m})^{m-1}

% === dK/dh = Ks * dSe/dh * d/dSe[Se^L * s^2] ===
term1  = L .* Se.^(L-1) .* (s.^2);
term2  = 2 .* Se.^L .* s .* r_pow_m1 .* Se.^(1./m - 1);
bracket = term1 + term2;

Kp = Ks .* dSe_du .* bracket;

% Column vector
Kp = Kp(:);

end
