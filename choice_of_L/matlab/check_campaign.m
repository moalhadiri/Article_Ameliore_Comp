function check_campaign()
% Quick checks before the 36 runs; no solver threshold is changed.
settings = campaign_settings();
check_gmres_refinement();
[p,t,~,~,pbz] = kpde3dumsh(0,1,0,1,0,1,5,5,5);
[up,ibcd] = initial_condition(p,pbz);
inodes = setdiff((1:size(p,1))',ibcd);
mass = kpde3dmass(p,t,1);
assert(any(up==0) && min(up)<-5,'Wrong initial condition.');

% Algebraic test of the Dirichlet lifting used by the solver
A = mass + kpde3drgd(p,t,1,1,1);
exact = sin(p(:,1))+cos(p(:,2))+p(:,3);
exact(ibcd) = -5;
lifting = zeros(size(up)); lifting(ibcd) = -5;
rhs = A*exact-A*lifting;
assert(norm(A(inodes,inodes)*exact(inodes)-rhs(inodes))<1e-10, ...
    'Wrong reduction of the Dirichlet condition.');

% One short time step for each value of L on a coarse mesh
for L = settings.L_values
    ML = kpde3dmass(p,t,L*ones(size(up)));
    assert(norm(ML-L*mass,'fro')<1e-12,'Inconsistent mass matrix for constant L.');
    rng(0);
    [u,~,~,diagnostic] = solve_Lscheme(L,p,t,0.02,ibcd,inodes, ...
        settings.eps1,0.02,up,3,4,settings.linear_options);
    history = diagnostic.lscheme_convergence;
    assert(history.converged && all(isfinite(u)) && all(u(ibcd)==-5), ...
        'The short run failed.');
    res = nonlinear_residual(u,up,p,t,0.02,inodes);
    assert(isfinite(res) && res<=settings.residual_tolerance, ...
        'Nonlinear residual of the short run too large.');
    fprintf('Check L=%.6g passed: residual=%.3e\n',L,res);
end
fprintf('All checks passed: GMRES refinement, mass matrix, Dirichlet lifting, four short runs.\n');
end
