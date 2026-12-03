function g=dd(u,p,t)
% DD  Element average of g2'*ell' times dz u.
[~,~,dzu]=edp3dgrad(p,t,u);
g1=dg2(u).*ellp(u);
c=(g1(t(:,1))+g1(t(:,2))+g1(t(:,3))+g1(t(:,4)))./4;
g=c.*dzu;
