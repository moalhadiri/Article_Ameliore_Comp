function g=a0(u,t)
% A0  Element average of kappa*g1: coefficient of the horizontal diffusion.
g0=kh(u).*g1(u);
g=(g0(t(:,1))+g0(t(:,2))+g0(t(:,3))+g0(t(:,4)))./4;