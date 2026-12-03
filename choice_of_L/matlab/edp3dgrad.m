function [dxu,dyu,dzu]=edp3dgrad(p,t,u)
% EDP3DGRAD  Gradient of a P1 field on each tetrahedron.
it1=t(:,1);
it2=t(:,2);
it3=t(:,3);
it4=t(:,4);

ut1=u(it1);
ut2=u(it2);
ut3=u(it3);
ut4=u(it4);

[~,g1,g2,g3,g4]=kpde3dgphi(p,t);

dxu = ut1.*g1(:,1)+ut2.*g2(:,1)+ut3.*g3(:,1)+ut4.*g4(:,1);
dyu = ut1.*g1(:,2)+ut2.*g2(:,2)+ut3.*g3(:,2)+ut4.*g4(:,2);
dzu = ut1.*g1(:,3)+ut2.*g2(:,3)+ut3.*g3(:,3)+ut4.*g4(:,3);
end