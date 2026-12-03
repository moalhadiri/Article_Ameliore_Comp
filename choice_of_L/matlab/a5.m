function g=a5(u,p,t)
% A5  Gravity term: element average of g2*ell' times dz u.
eps1=1e-8;
[~,~,dzu]=edp3dgrad(p,t,u);
g00=g2(u).*ellp(u);
c=(g00(t(:,1))+g00(t(:,2))+g00(t(:,3))+g00(t(:,4)))/4;
g=c.*(dzu+eps1);