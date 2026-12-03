function g=a4(u,p,t)
% A4  Vertical gradient term: element average of kappa*gz^2*g2' times dz u.
eps1=1e-8;
[~,~,dzu]=edp3dgrad(p,t,u);
g00=kh(u).*(gz(u).^2).*dg2(u);
c=(g00(t(:,1))+g00(t(:,2))+g00(t(:,3))+g00(t(:,4)))/4;
g=c.*(dzu+eps1);