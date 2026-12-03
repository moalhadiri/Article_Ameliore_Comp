function g=a3(u,t)
% A3  Element average of kappa*gz^2*g2: coefficient of the vertical diffusion.
g00=kh(u).*(gz(u).^2).*g2(u);
g=(g00(t(:,1))+g00(t(:,2))+g00(t(:,3))+g00(t(:,4)))/4;