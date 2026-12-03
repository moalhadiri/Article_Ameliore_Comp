function fval  =fex(x,y,z,t,test_id,L)
%          3 = constant right-hand side, f = 1.0e-4 or f = 0

if nargin < 5, test_id = 1; end

switch test_id
    case 1
        % ----- Test 1 -----
        u = -(1-t)*x.*(1-x).*y.^2.*(1-y).^2.*z.^2.*(1-z).^2;
        dut= x.*(1-x).*y.^2.*(1-y).^2.*z.^2.*(1-z).^2;
        duex_val = -(1-t).* (1-2.*x).*y.^2.*(1-y).^2.*z.^2.*(1-z).^2;
        duey_val = -(1-t).* x.*(1-x).*2.*y.*(1-y).*(1-2.*y).*z.^2.*(1-z).^2;
        duez_val = -(1-t).* x.*(1-x).*y.^2.*(1-y).^2.*2.*z.*(1-z).*(1-2.*z);
        
        dfxx    = -(1-t) .* (-2).*y.^2.*(1-y).^2.*z.^2.*(1-z).^2;
        d2y     = 2.*(1-y).^2 - 8.*y.*(1-y) + 2.*y.^2;
        dfyy    = -(1-t) .* x.*(1-x).*d2y.*z.^2.*(1-z).^2;
        d2z     = 2.*(1-z).^2 - 8.*z.*(1-z) + 2.*z.^2;
        dfzz    = -(1-t) .* x.*(1-x).*y.^2.*(1-y).^2.*d2z;

        % column vector
        u = u(:); dut=dut(:); duex_val = duex_val(:); duey_val = duey_val(:);
        duez_val = duez_val(:); dfxx = dfxx(:); dfyy = dfyy(:); dfzz = dfzz(:);
    

        % right-hand side
        fxyval = g1(u).*(kh(u).*(dfxx+dfyy)+khp(u).*(duex_val.^2+duey_val.^2));
        fz1val = g2(u).*( ell(u).*dfzz+ ellp(u).*(duez_val.^2));
        fz2val = g2(u).*ellp(u).* duez_val; 
        fval =(dut.*dtheta_vg(u)-(fxyval + fz1val + fz2val));

    case 2
      %   ----- Test 2 -----
      % 
      % 
      %   column vector
      % 
      %   right-hand side

    case 3
        % ----- Test 3 -----
        % constant right-hand side (vectorized)
          fval =0.0;
    otherwise
        error('fex: unknown test_id (%d). Use 1, 2 or 3.', test_id);
end
