function [u0,ibcd] = initial_condition(p,pbz)
% Initially saturated clay (psi = 0) with a dry spherical inclusion and a
% crack (uex, case 4). The Dirichlet condition is imposed on the face z = 0;
% the other faces carry the natural boundary condition.
u0 = uex(p(:,1),p(:,2),p(:,3),0,4);
u0 = u0(:);
ibcd = pbz(:,1);
end
