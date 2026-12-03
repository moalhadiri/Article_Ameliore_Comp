function D = kpde3div(p, t, nu1, nu2, nu3)
% KPDE3DIV  3D advection matrix: D_ij = int_T (nu . grad phi_j) phi_i dx
%
% Input:
%   p: np x 3, node coordinates
%   t: nt x 4, tetrahedra
%   nu1: x-component of the velocity (scalar, np*1 or nt*1)
%   nu2: y-component of the velocity
%   nu3: z-component of the velocity
%
% Output:
%   D: sparse np x np matrix
%

np = size(p,1); nt = size(t,1);

% 1. Coefficients (constant on each element)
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

% 2. Volumes and gradients of the shape functions
[vol, g1, g2, g3, g4] = kpde3dgphi(p, t);
g = {g1, g2, g3, g4};

% 3. Quadrature weight
coef = vol / 20; % since int_T phi_i phi_j dx = V/20 (i ~= j) and V/10 (i = j)

% 4. Assembly
D = sparse(np, np);
for i = 1:4
    for j = 1:4
        % nu . grad(phi_j)
        vdotgrad = c1 .* g{j}(:,1) + c2 .* g{j}(:,2) + c3 .* g{j}(:,3);
        % int phi_i (nu . grad phi_j) dx ~ (nu . grad phi_j) * int phi_i dx = (nu . grad phi_j) * V/20 or V/10
        if i == j
            weight = vol / 10;
        else
            weight = coef;
        end
        D = D + sparse(t(:,i), t(:,j), weight .* vdotgrad, np, np);
    end
end

end