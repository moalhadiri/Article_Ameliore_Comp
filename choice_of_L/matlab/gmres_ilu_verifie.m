function [x,info] = gmres_ilu_verifie(A,b,options,Lpre,Upre,solver)
% GMRES controls the preconditioned residual. Refine if the true residual
% is still above 10*tol_gmres, without exceeding the total iteration budget.
% The optional solver is only used for regression tests.
if nargin<6, solver = @gmres; end
assert(options.tol_gmres>0 && options.tol_gmres<1);
assert(options.maxit_total>=1 && options.maxit_total==fix(options.maxit_total));
assert(options.restart>=1 && options.restart==fix(options.restart));
target = 10*options.tol_gmres;
budget = options.maxit_total;
call_tolerance = options.tol_gmres;
x = zeros(size(b));
info = struct('accepted',false,'iterations',[],'flags',[],'relres',[], ...
    'true_relres',[],'tolerances',[],'reason','');
max_attempts = 4;
for attempt = 1:max_attempts
    remaining = budget-sum(info.iterations);
    if remaining<=0
        info.reason = 'Budget total GMRES epuise';
        break;
    end
    restart = min([options.restart,size(A,1),remaining]);
    if restart==size(A,1)
        maxit = min(remaining,size(A,1));
    else
        % floor keeps the refinements within the iteration budget.
        maxit = max(1,floor(remaining/restart));
    end
    [candidate,flag,relres,~,resvec] = solver( ...
        A,b,restart,call_tolerance,maxit,Lpre,Upre,x);
    true_relres = norm(b-A*candidate)/max(norm(b),realmin);
    iterations = numel(resvec)-1;
    info.iterations(end+1,1) = iterations;
    info.flags(end+1,1) = flag;
    info.relres(end+1,1) = relres;
    info.true_relres(end+1,1) = true_relres;
    info.tolerances(end+1,1) = call_tolerance;
    x = candidate;
    if flag~=0 || any(~isfinite(x)) || ~isfinite(relres) || ~isfinite(true_relres)
        info.reason = 'GMRES failed or non-finite result';
        break;
    end
    if true_relres<=target
        info.accepted = true;
        return;
    end
    if sum(info.iterations)>=budget
        info.reason = 'Budget total GMRES epuise';
        break;
    end
    if attempt==max_attempts
        info.reason = 'True residual still too large after refinements';
        break;
    end
    % Also start from the residual actually reached: with a good ILU it
    % can be much smaller than the requested tolerance.
    next_tolerance = max(eps,min(0.1*call_tolerance, ...
        relres*0.5*target/true_relres));
    if next_tolerance>=call_tolerance
        info.reason = 'Machine precision reached';
        break;
    end
    fprintf(['  GMRES returned flag=0 but the true residual is %.3e > %.3e; ', ...
        'refinement %d, preconditioned tolerance %.3e -> %.3e\n'], ...
        true_relres,target,attempt,call_tolerance,next_tolerance);
    call_tolerance = next_tolerance;
end
end
