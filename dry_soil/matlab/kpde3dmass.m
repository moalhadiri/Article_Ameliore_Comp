function M=kpde3dmass(p,t,alfa)
% KPDE3DMASS  P1 mass matrix
% M = kpde3dmass(p,t,alfa)
%--------------------------------------------------------------------
%
%  Input:
%         p: node coordinates, np*3
%         t: tetrahedron vertices, nt*4
%      alfa: scalar or column vector
%             If length(alfa) = np, alfa is given at the nodes
%             If length(alfa) = nt, alfa is given on the tetrahedra
%
%  Output:
%       M: mass matrix (symmetric positive definite)
%             sparse np*np
%--------------------------------------------------------------------
% (c) J. Koko, LIMOS 2015, koko@isima.fr
%--------------------------------------------------------------------
np=size(p,1); nt=size(t,1); [m1,m2]=size(alfa);
if (m1==1 || m1==nt)
    c=alfa; 
else
    c=(alfa(t(:,1))+alfa(t(:,2))+alfa(t(:,3))+alfa(t(:,4)))/4;
end
% element areas
vol=kpde3dgphi(p,t); c=c.*vol/20;  
M=sparse(np,np);
% entries below the diagonal
for i=1:4
    for j=1:i-1             
        M=M+sparse(t(:,i),t(:,j),c,np,np);
    end
end
% transpose
M=M+M.';                           
% diagonal entries
for i=1:4
    M=M+sparse(t(:,i),t(:,i),2*c,np,np); 
end
end