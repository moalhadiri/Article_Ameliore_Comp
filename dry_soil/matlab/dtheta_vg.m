function dtheta = dtheta_vg(u)
%--------------------------------------------------------------
% Derivative dtheta/dpsi
%
% theta(psi) = theta_r + (theta_s - theta_r) * [1 + (-alpha psi)^n]^(-m)   for psi <= 0
% theta(psi) = theta_s                                                     for psi > 0
%
% dtheta/dpsi (psi <= 0):
%  -(alpha*m*n*(-alpha*psi)^(n - 1)*(theta_r - theta_s))/((-alpha*psi)^n + 1)^(m + 1)
%--------------------------------------------------------------

[~,~,~,~,~,~, ~,~, ...
          alpha,~,~,theta_r,theta_s, n,m,~] = parametre();

dtheta = zeros(size(u));  % same size as u
% for u > 0, dtheta stays 0

mask = (u <= 0);
if any(mask(:))
    % Vectorized formula
    dtheta(mask) = -(alpha .* m .* n .* (-alpha .* u(mask)).^(n - 1) .* (theta_r - theta_s)) ...
                   ./ ((-alpha .* u(mask)).^n + 1).^(m + 1);
end

end
