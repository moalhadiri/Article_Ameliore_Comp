function value = nonlinear_residual(u,up,p,t,tau,inodes)
% Normalized residual of the discrete nonlinear problem at the interior
% nodes. It uses the same quadrature and coefficients as the solver and
% does not depend on L.
R = kpde3drgd(p,t,a0(u,t),a0(u,t),a3(u,t));
nux = a2(u,p,t); nuz = a4(u,p,t);
D = kpde3div(p,t,nux,nux,nuz);
previous = kpde3drhs(p,t,theta_vg(up));
current = kpde3drhs(p,t,theta_vg(u));
source = kpde3drhs(p,t,a5(u,p,t));
diffusion = tau*((R+D)*u-source);
r = current-previous+diffusion;
scale = max([norm(current(inodes)),norm(previous(inodes)),norm(diffusion(inodes)),realmin]);
value = norm(r(inodes))/scale;
end
