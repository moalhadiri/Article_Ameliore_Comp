function g=a2(u,p,t)
% A2  Horizontal gradient term: element average of kappa*g1' times (dx u + dy u).
eps1=1e-8;
[dxu,dyu,~]=edp3dgrad(p,t,u);
g00=kh(u).*dg1(u);
c=(g00(t(:,1))+g00(t(:,2))+g00(t(:,3))+g00(t(:,4)))/4;
g=c.*(dxu+dyu+eps1);
