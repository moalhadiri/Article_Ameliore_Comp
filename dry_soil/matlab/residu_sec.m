function F = residu_sec(p,t,u,up,k,time,test_id,Mstab)
% RESIDU_SEC  Residual of the discrete implicit Euler problem whose L-scheme
% (solveSolSec) is the fixed point:
%   F(u) = <theta(u) - theta(up), v> + k [ Rp(u) u + D(u) u - b1(u) - b_f ].
% When the L-scheme has converged, ML*u cancels and we get F(u) = 0:
% so Newton, Picard, the L-scheme and the modified L-scheme solve the SAME problem.
if nargin < 6, time = 0; end
if nargin < 7, test_id = 3; end
if nargin < 8, Mstab = 0; end
Rp = kpde3drgd(p,t,a0(u,t),a0(u,t),a3(u,t));
nux = a2(u,p,t);
nuz = a4(u,p,t);
D  = kpde3div(p,t,nux,nux,nuz);
fh = fex(p(:,1),p(:,2),p(:,3),time,test_id,Mstab);
bf = kpde3drhs(p,t,fh);
b1 = kpde3drhs(p,t,a5(u,p,t));
F = kpde3drhs(p,t,theta_vg(u)) - kpde3drhs(p,t,theta_vg(up)) ...
    + k*(Rp*u + D*u - b1 - bf);
end
