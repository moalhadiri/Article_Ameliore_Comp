function [ue,duex_val,duey_val,duez_val]=uex(x,y,z,t,test_cond)
% UEX  Initial or exact fields used by the tests (test_cond = 1, 2, 3 or 4).
%   3 = ur + (us-ur)*S(r^2)*P(x,y,z), a smooth field without constant zones
if nargin<5, test_cond=1; end


switch test_cond
    case 1
        
       time_factor=(1-t);
        duex_val = -time_factor .* (1-2*x) .* y.^2.*(1-y).^2 .* z.^2.*(1-z).^2;
        duey_val = -time_factor .* x.*(1-x) .* 2.*y.*(1-y).*(1-2*y) .* z.^2.*(1-z).^2;
        duez_val = -time_factor .* x.*(1-x) .* y.^2.*(1-y).^2 .* 2.*z.*(1-z).*(1-2*z);
    case 2
        ue=(1-t)*x.*y.*z.*(x-1).*(y-1).*(z-1);
        duex_val=(1-t)*(2*x-1).*y.*(y-1).*z.*(z-1);
        duey_val=(1-t)*x.*(x-1).*(2*y-1).*z.*(z-1);
        duez_val=(1-t)*x.*(x-1).*y.*(y-1).*(2*z-1);
    case 3
        % 
        ur =-5;

        R0sq = 0.1;  % Larger radius
        r2 = (x-0.5).^2 + (y-0.5).^2 + (z-0.5).^2;

        denom = 1 - exp(-R0sq);
        S = (1 - exp(r2 - R0sq)) ./ denom;
        

        mask = (r2 <= R0sq);
        S = S .* mask;

        u_ext = ur;
        u_centre =-1;  % Starting value
        ue = ur + (u_centre - u_ext) * S;

        % No exact derivative available: set to zero
        duex_val = zeros(size(ue));
        duey_val = zeros(size(ue));
        duez_val = zeros(size(ue));
    case 4
        cx = 0.4; cy = 0.4; cz = 0.4;

            % Physical parameters
            us = 1.26;          % value at the centre
            ur = 0.0000;        % background value
            R2 = 0.09;          % radius^2, i.e. radius = 0.3

            % Coordinates relative to the centre
            dx = x - cx;  
            dy = y - cy;  
            dz = z - cz;

            % Radial distance
            r2 = dx.^2 + dy.^2 + dz.^2;
            r = sqrt(r2);

            % ---- Spatial window, as in c0(x,y,z) ----
            % abs(x-0.5) > 0.05 or y > 0.7: geometric filter
            mask = ((abs(x - cx) > 0.09) | (y > 0.5)) & (r <= 0.2);

            % ---- Smooth bump function ----
            denom = 1 - exp(-R2);
            inside = (r2 < R2) & mask;   % interior nodes inside the window only

            % Value
            ue = ur .* ones(size(r2));
            ue(inside) = (us - ur) .* (0.5 - exp(r2(inside) - R2) ./ denom) + ur;

            % ---- Gradient (interior nodes in the active zone only) ----
            duex_val = zeros(size(r2));
            duey_val = zeros(size(r2));
            duez_val = zeros(size(r2));

            coef = -(us - ur) .* exp(r2(inside) - R2) ./ denom;   % dU/dr2
            duex_val(inside) = 2 .* coef .* dx(inside);
            duey_val(inside) = 2 .* coef .* dy(inside);
            duez_val(inside) = 2 .* coef .* dz(inside);

    otherwise
        error('uex: unknown test_id (%d). Use 1, 2, 3 or 4.',test_cond);
end
ue=ue(:);
duex_val=duex_val(:);
duey_val=duey_val(:);
duez_val=duez_val(:);
end

