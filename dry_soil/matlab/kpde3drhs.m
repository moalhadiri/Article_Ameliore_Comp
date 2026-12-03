function b=kpde3drhs(p,t,f)
% KPDE3DRHS  P1 right-hand side
%--------------------------------------------------------------------
%
% Input:
%      p: node coordinates, np*3
%      t: tetrahedron vertices, nt*4
%      f: source term, column vector np*1 or nt*1
%          If length(f) = np, f is given at the nodes
%          If length(f) = nt, f is given on the tetrahedra
%
% Output:
%      b: right-hand side, np*1
%--------------------------------------------------------------------
% (c) J. Koko, LIMOS 2015, koko@isima.fr
%--------------------------------------------------------------------
 
np=size(p,1); nt=size(t,1); [m1,m2]=size(f);
if ( m1==1 || m1==nt ) 
    ff=f ;
else
    ff=(f(t(:,1))+f(t(:,2))+f(t(:,3))+f(t(:,4)))/4; 
end
vol=kpde3dgphi(p,t);  ff=ff.*vol/4;
b=sparse(np,1); 
for i=1:4
    b=b+sparse(t(:,i),1,ff,np,1); 
end
b=full(b);
end