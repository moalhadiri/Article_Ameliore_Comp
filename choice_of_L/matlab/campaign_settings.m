function settings = campaign_settings()
% Numerical settings of the campaign on the choice of L (Section 5.5.1).
% Four constant values of L: three between sup(theta')/2 and sup(theta')
% on the range of the solution, and sup(theta') over all non-positive heads.
settings.L_values = [0.007 0.008 0.009 0.013512];
settings.full_T = 0.5;
settings.eps1 = 1e-5;                 % tolerance on the relative increment
settings.residual_tolerance = 1e-4;   % a step is accepted only below this residual
settings.boundary_value = -5;         % head imposed on the face z = 0
settings.linear_options = struct('tol_gmres',1e-6,'restart',500, ...
    'maxit_total',500,'ilu_droptol',1e-3,'reuseEvery',3,'maxit_nonlinear',1000);
end
