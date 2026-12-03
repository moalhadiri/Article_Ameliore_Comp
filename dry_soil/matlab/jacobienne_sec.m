function J = jacobienne_sec(p,t,u,k)
% JACOBIENNE_SEC  Exact Jacobian of residu_sec with respect to u (P1, 3D).
% The coefficients of the matrices kpde3drgd / kpde3div and of the right-hand side a5
% are element averages of nodal functions; their derivative
% with respect to u_j is f'(u_j)/4. The scalar derivatives f' are computed by
% centred differences (relative step 1e-6): accurate to about 1e-9, checked with
% verifier_jacobienne.m.
np = size(p,1); nt = size(t,1); e8 = 1e-8;
[vol,G1,G2,G3,G4] = kpde3dgphi(p,t);
G = {G1,G2,G3,G4};
[dxu,dyu,dzu] = edp3dgrad(p,t,u);
sxy = dxu + dyu;

% Coefficients at the nodes (same formulas as a0, a2, a3, a4, a5)
F0 = @(v) kh(v).*g1(v);                 % a0
F3 = @(v) kh(v).*(gz(v).^2).*g2(v);     % a3
F2 = @(v) kh(v).*dg1(v);                % a2 / (dx+dy)
F4 = @(v) kh(v).*(gz(v).^2).*dg2(v);    % a4 / dz
F5 = @(v) g2(v).*ellp(v);               % a5 / dz

d0 = dnum(F0,u); d3 = dnum(F3,u); d2 = dnum(F2,u); d4 = dnum(F4,u); d5 = dnum(F5,u);
d0e = d0(t)/4; d3e = d3(t)/4; d2e = d2(t)/4; d4e = d4(t)/4; d5e = d5(t)/4;   % nt x 4
f2 = F2(u); f4 = F4(u); f5 = F5(u);
m2 = mean(f2(t),2); m4 = mean(f4(t),2); m5 = mean(f5(t),2);

% Terms Hxy_i = sum_j w_ij (dphi_j/dx + dphi_j/dy) u_j, and Hz_i the same in z
U = u(t);
Hxy = cell(1,4); Hz = cell(1,4);
for i = 1:4
    Hxy{i} = zeros(nt,1); Hz{i} = zeros(nt,1);
    for j = 1:4
        if i == j, w = vol/10; else, w = vol/20; end
        Hxy{i} = Hxy{i} + w.*(G{j}(:,1)+G{j}(:,2)).*U(:,j);
        Hz{i}  = Hz{i}  + w.*G{j}(:,3).*U(:,j);
    end
end

I = zeros(16*nt,1); Jc = I; V = I; Vq = I; pos = 0;
for i = 1:4
    hi = G{i}(:,1).*dxu + G{i}(:,2).*dyu;
    vi = G{i}(:,3).*dzu;
    for l = 1:4
        c = vol.*(d0e(:,l).*hi + d3e(:,l).*vi);                          % d(Rp)/du . u
        c = c + (d2e(:,l).*(sxy+e8) + m2.*(G{l}(:,1)+G{l}(:,2))).*Hxy{i}; % d(D)/du . u
        c = c + (d4e(:,l).*(dzu+e8) + m4.*G{l}(:,3)).*Hz{i};
        c = c - vol/4.*(d5e(:,l).*(dzu+e8) + m5.*G{l}(:,3));             % -d b1/du
        idx = pos+(1:nt);
        I(idx) = t(:,i); Jc(idx) = t(:,l); V(idx) = k*c; Vq(idx) = vol/16;
        pos = pos + nt;
    end
end
Jcoef = sparse(I,Jc,V,np,np);
Q     = sparse(I,Jc,Vq,np,np);          % d/du_j of kpde3drhs(theta(u)) = Q*diag(theta')

Rp = kpde3drgd(p,t,a0(u,t),a0(u,t),a3(u,t));
nux = a2(u,p,t); nuz = a4(u,p,t);
D  = kpde3div(p,t,nux,nux,nuz);
J = Jcoef + k*(Rp + D) + Q*spdiags(dtheta_vg(u),0,np,np);
end

function d = dnum(f,u)
h = 1e-6*max(1,abs(u));
d = (f(u+h) - f(u-h))./(2*h);
end
