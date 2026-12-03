function [u,iterNL,kappa_hist,cond_diagnostic] = solveNewtonSec( ...
    lambda,p,t,k,ibcd,inodes,eps1,time,up,test_id,test_cond,linear_options)
% SOLVENEWTONSEC  Newton's method for the time step t^n of the dry soil case.
% Same discrete problem as solveSolSec (residu_sec), same stopping criterion
% (relative increment in the L2 norm), same linear solver (GMRES + ILU,
% gmres_ilu_verifie), same Dirichlet conditions. Only the linearization
% changes: J(u^{i-1}) du = -F(u^{i-1}),  u^i = u^{i-1} + lambda*du.
%   lambda = 1: plain Newton (no damping).
% The ILU factorization is rebuilt at each iteration, since the Jacobian changes.
%#ok<*INUSD>
psiD = -5; if isfield(linear_options,'psiD'), psiD = linear_options.psiD; end
IterMaxNL = 100;
if isfield(linear_options,'maxit_newton'), IterMaxNL = linear_options.maxit_newton; end

M = kpde3dmass(p,t,1);
u = up; u(ibcd) = psiD; u1 = u;

opts_ilu.type = 'ilutp'; opts_ilu.droptol = linear_options.ilu_droptol; opts_ilu.udiag = 1;
gmres_options = struct('tol_gmres',linear_options.tol_gmres, ...
    'restart',linear_options.restart,'maxit_total',linear_options.maxit_total);

kappa_hist = NaN(IterMaxNL,1);
conv = struct('time',time,'tolerance',eps1,'relative_error',NaN(IterMaxNL,1), ...
    'residual_norm',NaN(IterMaxNL+1,1),'gmres_iterations',NaN(IterMaxNL,1), ...
    'linear_true_relres',NaN(IterMaxNL,1),'status','RUNNING','failure_message','');
gmres_sum = 0; gmres_calls = 0;
err = 1; iterNL = 0;
try
    while err > eps1 && iterNL < IterMaxNL
        iterNL = iterNL + 1;
        F = residu_sec(p,t,u,up,k,time,test_id,0);
        F = F(inodes);
        conv.residual_norm(iterNL) = norm(F);
        J = jacobienne_sec(p,t,u,k);
        J = J(inodes,inodes);
        if iterNL == 1
            kappa_hist(iterNL) = condest(J);
        else
            kappa_hist(iterNL) = kappa_hist(iterNL-1);
        end
        perm = amd(J); Jp = J(perm,perm);
        [Lpre,Upre] = ilu(Jp,opts_ilu);
        [dup,info] = gmres_ilu_verifie(Jp,-F(perm),gmres_options,Lpre,Upre);
        conv.gmres_iterations(iterNL) = sum(info.iterations);
        conv.linear_true_relres(iterNL) = info.true_relres(end);
        gmres_sum = gmres_sum + sum(info.iterations); gmres_calls = gmres_calls + numel(info.iterations);
        if ~info.accepted
            error('solveNewtonSec:GMRESFailure','GMRES + ILU: %s (Newton iteration %d)',info.reason,iterNL);
        end
        du = zeros(size(F)); du(perm) = dup;
        u(inodes) = u(inodes) + lambda*du;
        if any(~isfinite(u))
            error('solveNewtonSec:NonFinite','Non-finite iterate (Newton iteration %d)',iterNL);
        end
        d = u - u1;
        err = sqrt((d'*M*d)/max(u1'*M*u1,1e-12));
        conv.relative_error(iterNL) = err;
        fprintf('  t=%.6g | Newton iteration=%d | increment=%.3e | residual=%.3e | GMRES=%d\n', ...
            time,iterNL,err,conv.residual_norm(iterNL),conv.gmres_iterations(iterNL));
        u1 = u;
    end
    Ff = residu_sec(p,t,u,up,k,time,test_id,0);
    conv.residual_norm(iterNL+1) = norm(Ff(inodes));
    if err <= eps1, conv.status = 'CONVERGED'; else, conv.status = 'NOT_CONVERGED'; end
catch ME
    conv.status = 'FAILED'; conv.failure_message = ME.message;
end
conv.relative_error = conv.relative_error(1:iterNL);
conv.residual_norm = conv.residual_norm(1:iterNL+1);
conv.gmres_iterations = conv.gmres_iterations(1:iterNL);
conv.linear_true_relres = conv.linear_true_relres(1:iterNL);
conv.converged = strcmp(conv.status,'CONVERGED');
kappa_hist = kappa_hist(1:max(iterNL,1));
cond_diagnostic.final_kappa = kappa_hist(end);
cond_diagnostic.max_kappa = max(kappa_hist);
cond_diagnostic.mean_kappa = mean(kappa_hist,'omitnan');
cond_diagnostic.gmres_calls = gmres_calls;
cond_diagnostic.gmres_it_avg = gmres_sum/max(gmres_calls,1);
cond_diagnostic.lscheme_convergence = conv;   % same field name as in solveSolSec
end
