function d2theta = d2theta_vg(u)
%--------------------------------------------------------------
% Second derivative d2theta/dpsi2
%
% d2theta/dpsi2 (psi <= 0):
%  -(m*n*(-alpha*psi)^n*(theta_r - theta_s)*((-alpha*psi)^n - n + m*n*(-alpha*psi)^n + 1)) ...
%   /(psi^2*((-alpha*psi)^n + 1)^(m + 2))
%--------------------------------------------------------------

[~,~,~,~,~,~, ~,~, ...
          alpha,~,~,theta_r,theta_s, n,m,~] = parametre();

d2theta = zeros(size(u));  % same size as u
% for u > 0, d2theta stays 0

mask = (u <= 0);
if any(mask(:))
    d2theta(mask) = -( m .* n .* (-alpha .* u(mask)).^n .* (theta_r - theta_s) .* ...
                       ( (-alpha .* u(mask)).^n - n + m .* n .* (-alpha .* u(mask)).^n + 1 ) ) ...
                    ./ ( (u(mask)).^2 .* ( (-alpha .* u(mask)).^n + 1 ).^(m + 2) );
end

end
