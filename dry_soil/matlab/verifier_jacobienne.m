function erreur = verifier_jacobienne(nx)
% VERIFIER_JACOBIENNE  Compares jacobienne_sec with a finite-difference Jacobian
% of residu_sec (coarse mesh). Run it once before the campaign:
%   >> verifier_jacobienne(5)      % relative error should be about 1e-8 or less
if nargin < 1, nx = 5; end
[p,t,pbx,pby,pbz] = kpde3dumsh(0,1,0,1,0,1,nx,nx,nx);
up = initialisation_sol_sec(p,pbx,pby,pbz,-100,-1);
rng(0); u = up + 3*randn(size(up));
k = 0.02;
J = full(jacobienne_sec(p,t,u,k));
Jfd = zeros(size(J));
for j = 1:numel(u)
    d = 1e-5*max(1,abs(u(j))); e = zeros(size(u)); e(j) = d;
    Jfd(:,j) = (residu_sec(p,t,u+e,up,k) - residu_sec(p,t,u-e,up,k))/(2*d);
end
erreur = max(abs(J(:)-Jfd(:)))/max(abs(Jfd(:)));
fprintf('Relative error, analytical vs finite-difference Jacobian: %.3e\n',erreur);
if erreur > 1e-6
    warning('The Jacobian looks wrong: do not run the Newton campaign.');
end
end
