function theta = theta_vg(u)
%--------------------------------------------------------------
% Volumetric water content theta(u)
% van Genuchten law (1980)
%
% Inputs:
%   u        : matric pressure head (psi)
%   theta_r  : residual water content
%   theta_s  : water content at saturation
%   alpha    : van Genuchten parameter (1/length)
%   n        : van Genuchten parameter (> 1)
[~,~,~,~,~,~, ~,~, ...
          alpha,~,~,theta_r,theta_s, n,m,~] = parametre();
% Output:
%   theta    : volumetric water content (m3/m3)
%--------------------------------------------------------------



theta = zeros(size(u));  % initialization

% Unsaturated part (u < 0)
mask = (u < 0);
if any(mask(:))
    theta(mask) = theta_r + (theta_s - theta_r) .* ...
        (1 + (alpha .* abs(u(mask))).^n).^(-m);
end

% Saturated part (u >= 0)
mask_sat = (u >= 0);
if any(mask_sat(:))
    theta(mask_sat) = theta_s;
end

end
