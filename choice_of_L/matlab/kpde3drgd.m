function R=kpde3drgd(p,t,nu1,nu2,nu3)
% KPDE3DRGD  3D stiffness matrix with three different constants
%-----------------------------------------------------------------------
% Synopsis:
np=size(p,1); nt=size(t,1);

% 1. Check the sizes of the velocity components
[m1,m2]=size(nu1);
if (m2>1 || (m1>1 && m1~=nt && m1~=np))
    error('nu1 must be a column vector of length np or nt')
end
[m1,m2]=size(nu2);
if (m2>1 || (m1>1 && m1~=nt && m1~=np))
    error('nu2 must be a column vector of length np or nt')
end
[m1,m2]=size(nu3);
if (m2>1 || (m1>1 && m1~=nt && m1~=np))
    error('nu3 must be a column vector of length np or nt')
end

% 2. Constants at the element centroids
if size(nu1,1)==1 || size(nu1,1)==nt
    c1 = nu1;
else
    c1 = (nu1(t(:,1)) + nu1(t(:,2)) + nu1(t(:,3)) + nu1(t(:,4)))/4;
end

if size(nu2,1)==1 || size(nu2,1)==nt
    c2 = nu2;
else
    c2 = (nu2(t(:,1)) + nu2(t(:,2)) + nu2(t(:,3)) + nu2(t(:,4)))/4;
end

if size(nu3,1)==1 || size(nu3,1)==nt
    c3 = nu3;
else
    c3 = (nu3(t(:,1)) + nu3(t(:,2)) + nu3(t(:,3)) + nu3(t(:,4)))/4;
end

% 3. Gradients of the basis functions
[vol,g1,g2,g3,g4]=kpde3dgphi(p,t);
g={g1 g2 g3 g4};

% 4. Assembly of the entries below the diagonal
R=sparse(np,np);
for i=1:4
    for j=1:i-1
        % Scale each gradient component by its own constant
        grad_prod = c1.*g{i}(:,1).*g{j}(:,1) + ...
                   c2.*g{i}(:,2).*g{j}(:,2) + ...
                   c3.*g{i}(:,3).*g{j}(:,3);
        R = R + sparse(t(:,i), t(:,j), vol.*grad_prod, np, np);
    end
end

% 5. Transpose
R = R + R.';

% 6. Assembly of the diagonal entries
for i=1:4
    % Scale each gradient component by its own constant
    grad_sq = c1.*g{i}(:,1).^2 + ...
              c2.*g{i}(:,2).^2 + ...
              c3.*g{i}(:,3).^2;
    R = R + sparse(t(:,i), t(:,i), vol.*grad_sq, np, np);
end
end