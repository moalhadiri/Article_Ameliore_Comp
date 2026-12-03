function check_gmres_refinement()
% Regression tests of gmres_ilu_verifie: GMRES returns flag = 0 while the
% true (unpreconditioned) residual is still too large, the total budget of
% iterations, failures and non-finite results, and one real GMRES solve.
A = speye(2); b = ones(2,1);
Lpre = spdiags([1;1e8],0,2,2); Upre = speye(2);
options = struct('tol_gmres',1e-6,'restart',500,'maxit_total',500);
attempt_count = 0;
first_candidate = b-[0;1e-3];
[x,info] = gmres_ilu_verifie(A,b,options,Lpre,Upre,@mock_refinement);
assert(info.accepted && numel(info.iterations)==2 && norm(x-b)<1e-12, ...
    'The refinement on the true residual does not work.');
assert(info.flags(1)==0 && info.relres(1)<options.tol_gmres && ...
    info.true_relres(1)>10*options.tol_gmres, ...
    'The test does not reproduce flag = 0 with a large true residual.');
assert(info.tolerances(2)<info.relres(1),'The tolerance was not tightened enough.');
assert(sum(info.iterations)<=options.maxit_total,'Iteration budget exceeded.');

attempt_count = 0;
limited = options; limited.maxit_total = 1;
[~,limited_info] = gmres_ilu_verifie(A,b,limited,Lpre,Upre,@mock_refinement);
assert(~limited_info.accepted && sum(limited_info.iterations)==1 && attempt_count==1, ...
    'The total iteration budget is not respected.');
[~,failed_info] = gmres_ilu_verifie(A,b,options,Lpre,Upre,@mock_failure);
assert(~failed_info.accepted && numel(failed_info.flags)==1 && failed_info.flags(1)==1, ...
    'A GMRES failure was accepted or retried.');
[~,nan_info] = gmres_ilu_verifie(A,b,options,Lpre,Upre,@mock_nan);
assert(~nan_info.accepted && numel(nan_info.flags)==1, ...
    'A non-finite result was accepted.');

% Real GMRES on a small system, through the same wrapper as the solver
actual_A = sparse([4,-1;-1,3]); actual_b = [1;2];
opts_ilu = struct('type','ilutp','droptol',1e-3,'udiag',1);
[actual_L,actual_U] = ilu(actual_A,opts_ilu);
[actual_x,actual_info] = gmres_ilu_verifie(actual_A,actual_b,options,actual_L,actual_U);
assert(actual_info.accepted && norm(actual_b-actual_A*actual_x)/norm(actual_b)<=1e-5);
fprintf('GMRES refinement checks passed.\n');

    function [candidate,flag,relres,it,resvec] = mock_refinement(mat,rhs,~,tol,~,lp,up,x0)
        attempt_count = attempt_count+1;
        if attempt_count==1
            candidate = first_candidate;
        else
            assert(norm(x0-first_candidate)<1e-12,'The previous iterate was not reused.');
            candidate = rhs;
        end
        flag = 0;
        relres = norm(up\(lp\(rhs-mat*candidate)))/norm(up\(lp\rhs));
        assert(relres<=tol,'The mock GMRES violates its own criterion.');
        it = [0,1];
        resvec = [norm(rhs-mat*x0);norm(rhs-mat*candidate)];
    end
end

function [x,flag,relres,it,resvec] = mock_failure(~,b,~,~,~,~,~,~)
x = zeros(size(b)); flag = 1; relres = 1; it = [0,1]; resvec = [1;1];
end

function [x,flag,relres,it,resvec] = mock_nan(~,b,~,~,~,~,~,~)
x = NaN(size(b)); flag = 0; relres = NaN; it = [0,1]; resvec = [1;NaN];
end
