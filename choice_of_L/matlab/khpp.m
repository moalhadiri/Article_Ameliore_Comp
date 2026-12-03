function Kpp = khpp(u)
% khpp(u): second derivative of K for the van Genuchten-Mualem law
% Here u = h (matric potential)
%
% Model:
%   Se(h) = (1 + (alpha*|h|)^n)^(-m) for h < 0;  Se = 1 for h >= 0
%   K(Se) = Ks * Se^L * ( 1 - (1 - Se^(1/m))^m )^2,  L = 1/2
%   K''(h) = Ks * [ Se''(h)*A(Se) + (Se'(h))^2 * A_Theta(Se) ]
%
% Parameters (from parametre())
[Theta_SL,e_SL,Theta_AE,e_AE,Theta_LM,e_LM, Theta_MS,e_MS, ...
           alpha,Kr,K0,theta_r,theta_s, n,m,Ks] = parametre();

% Mualem exponent
L = 0.5;

% column vector
u = u(:);

% ---------- Effective saturation ----------
Se = ones(size(u));       % saturated by default (h >= 0)
I  = (u < 0);             % unsaturated

if any(I)
    absu = abs(u(I));
    X    = (alpha*absu).^n;            % (alpha|h|)^n
    Se(I)= (1 + X).^(-m);              % Se(h)
end

% Physical bounds and numerical margin
epsSe = 1e-8;
Se = max(0,min(1,Se));
Se = min(max(Se,epsSe),1-epsSe);

% ---------- dSe/dh ----------
dSe_du = zeros(size(u));
if any(I)
    absu = abs(u(I));
    X    = (alpha*absu).^n;
    % dSe/dh = m n alpha^n |h|^(n-1) (1 + (alpha|h|)^n)^(-m-1), h < 0
    dSe_du(I) = m.*n.*(alpha.^n) .* (absu.^(n-1)) .* (1 + X).^(-m-1);
end
% h >= 0 -> dSe/dh = 0

% ---------- d2Se/dh2 ----------
d2Se_du2 = zeros(size(u));
if any(I)
    absu = abs(u(I));
    X    = (alpha*absu).^n;
    C    = m.*n.*(alpha.^n);
    term1 = -(C).*(n-1).* (absu.^(n-2)) .* (1 + X).^(-m-1);
    term2 =  (C).*(m+1).*n.*(alpha.^n) .* (absu.^(2*n-2)) .* (1 + X).^(-m-2);
    d2Se_du2(I) = term1 + term2;
end
% h >= 0 -> d2Se/dh2 = 0

% ---------- Auxiliary quantities ----------
Theta = Se;
T     = Theta.^(1/m);         % Se^{1/m}
omT   = 1 - T;                % 1 - Se^{1/m}
S     = 1 - omT.^m;           % s(Se) = 1 - (1 - Se^{1/m})^m
B     = omT.^(m-1);           % (1 - Se^{1/m})^{m-1}

% ---------- A(Theta) and A_Theta(Theta) for L = 1/2 ----------
A = 0.5.*Theta.^(-1/2).*(S.^2) ...
  + 2.*S.*B.*Theta.^(1/m - 1/2);

omT_pow_m_2 = omT.^(m-2);
A_Theta = (-0.25).*Theta.^(-3/2).*(S.^2) ...
        + (2/m).*S.*B.*Theta.^(1/m - 3/2) ...
        + 2.*(B.^2).*Theta.^(2/m - 3/2) ...
        - 2.*((m-1)/m).*S.*omT_pow_m_2.*Theta.^(2/m - 3/2);

% ---------- Second derivative of K ----------
Kpp = Ks .* ( d2Se_du2 .* A + (dSe_du.^2) .* A_Theta );

% column vector
Kpp = Kpp(:);
end

