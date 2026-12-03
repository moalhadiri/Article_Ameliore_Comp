function [u0,ibcd] = initialisation_sol_sec(p,pbx,pby,pbz,psi_ext,psi_centre)
% Dry soil: psi = psi_ext (-100 cm) everywhere and on the six faces,
% with a wetter spherical inclusion (psi = psi_centre = -1 cm at the centre).
if nargin < 5, psi_ext = -100; end
if nargin < 6, psi_centre = -1; end
r2 = sum((p-0.5).^2,2);
S = zeros(size(r2));
in = r2 <= 0.1;
S(in) = (1-exp(r2(in)-0.1))/(1-exp(-0.1));
u0 = psi_ext + (psi_centre-psi_ext)*S;
ibcd = unique([pbx(:);pby(:);pbz(:)]);
u0(ibcd) = psi_ext;
u0 = u0(:);
end
