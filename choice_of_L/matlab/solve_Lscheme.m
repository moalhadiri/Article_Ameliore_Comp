function [u1, iterNL, kappa_hist, diagnostic] = solve_Lscheme( ...
    L,p,t,k,ibcd,inodes,eps1,time,up,test_id,test_cond,linear_options)
% One time step of the L-scheme with a constant L (Algorithm 1, with the
% linearized volume term). The linear systems are solved by GMRES with an
% ILUTP preconditioner on the AMD-reordered matrix.
%
% Stopping test: sqrt((du'*M*du)/(u_prev'*M*u_prev)) <= eps1, with at
% most linear_options.maxit_nonlinear iterations.
%
% The Dirichlet lifting vector is -5 on the boundary nodes and zero at the
% interior nodes.

boundary_value = -5;
ubcd = zeros(size(up));
ubcd(ibcd) = boundary_value;

M = kpde3dmass(p,t,1);

err = 1;
iterNL = 0;
IterMaxNL = 1000;
if isfield(linear_options,'maxit_nonlinear'), IterMaxNL = linear_options.maxit_nonlinear; end

kappa_hist = zeros(IterMaxNL,1);

u1 = up;
u = up;
u(ibcd) = boundary_value;

tol_gmres = linear_options.tol_gmres;
restart_default = linear_options.restart;
maxit_total = linear_options.maxit_total;
reuseEvery = linear_options.reuseEvery;

opts_ilu.type = 'ilutp';
opts_ilu.droptol = linear_options.ilu_droptol;
opts_ilu.udiag = 1;

perm = [];
Lpre = [];
Upre = [];

gmres_iter_sum = 0;
gmres_calls = 0;
gmres_iter_history = {};
gmres_flag_history = {};
gmres_relres_history = {};

% Iteration history (diagnostics only; it does not change the iteration).
convergence = struct('time',time,'tolerance',eps1, ...
    'criterion','sqrt((du''*M*du)/max(u_previous''*M*u_previous,1e-12))', ...
    'iterations_attempted',0,'iterations_completed',0, ...
    'relative_error',NaN(IterMaxNL,1),'condition_number',NaN(IterMaxNL,1), ...
    'gmres_iterations',NaN(IterMaxNL,1),'gmres_flag',NaN(IterMaxNL,1), ...
    'gmres_relres',NaN(IterMaxNL,1),'status','RUNNING', ...
    'failure_id','','failure_message','');
convergence.linear_true_relres = NaN(IterMaxNL,1);
convergence.gmres_attempts = NaN(IterMaxNL,1);
convergence.gmres_tolerance_used = NaN(IterMaxNL,1);

try
while err > eps1 && iterNL < IterMaxNL
    iterNL = iterNL + 1;
    convergence.iterations_attempted = iterNL;

    % Matrix and right-hand side of the linearized problem
    ML = kpde3dmass(p,t,L*ones(size(u)));
    Rp = kpde3drgd(p,t,a0(u,t),a0(u,t),a3(u,t));

    nux = a2(u,p,t);
    nuz = a4(u,p,t);
    D = kpde3div(p,t,nux,nux,nuz);

    fh = fex(p(:,1),p(:,2),p(:,3),time,test_id,L);

    b      = kpde3drhs(p,t,fh);
    b1     = kpde3drhs(p,t,a5(u,p,t));
    b_vg_0 = kpde3drhs(p,t,theta_vg(up));
    b_vg_1 = kpde3drhs(p,t,theta_vg(u));

    b = k*b + k*b1 + ML*u + b_vg_0 - b_vg_1;
    A = ML + k*(Rp + D);

    % Dirichlet condition: lifting, then removal of the boundary rows and columns
    b = b - A*ubcd;

    b(ibcd) = [];
    A(:,ibcd) = [];
    A(ibcd,:) = [];

    % Condition number of the unpreconditioned matrix, first iteration only
    if iterNL == 1
        kappa = condest(A);
    else
        kappa = kappa_hist(iterNL-1);
    end
    kappa_hist(iterNL) = kappa;
    convergence.condition_number(iterNL) = kappa;

    % New AMD ordering and ILUTP factorization every reuseEvery iterations
    if isempty(perm) || mod(iterNL-1,reuseEvery) == 0 || isempty(Lpre)
        perm = amd(A);
        Ap = A(perm,perm);
        [Lpre,Upre] = ilu(Ap,opts_ilu);
    else
        Ap = A(perm,perm);
    end

    bp = b(perm);

    gmres_options = struct('tol_gmres',tol_gmres, ...
        'restart',restart_default,'maxit_total',maxit_total);
    [uip,linear_info] = gmres_ilu_verifie(Ap,bp,gmres_options,Lpre,Upre);
    flag = linear_info.flags(end);
    relres = linear_info.relres(end);
    convergence.linear_true_relres(iterNL) = linear_info.true_relres(end);
    itTotal = sum(linear_info.iterations);
    attempts = numel(linear_info.iterations);
    convergence.gmres_attempts(iterNL) = attempts;
    convergence.gmres_tolerance_used(iterNL) = linear_info.tolerances(end);

    for attempt = 1:attempts
        index = gmres_calls+attempt;
        gmres_iter_history{index} = linear_info.iterations(attempt); %#ok<AGROW>
        gmres_flag_history{index} = linear_info.flags(attempt); %#ok<AGROW>
        gmres_relres_history{index} = linear_info.relres(attempt); %#ok<AGROW>
    end
    convergence.gmres_iterations(iterNL) = itTotal;
    convergence.gmres_flag(iterNL) = flag;
    convergence.gmres_relres(iterNL) = relres;

    gmres_calls = gmres_calls+attempts;
    gmres_iter_sum = gmres_iter_sum+itTotal;

    if ~linear_info.accepted
        error('solve_Lscheme:GMRESFailure', ...
            ['GMRES + ILU: flag=%d, preconditioned relres=%.3e, ', ...
             'true relres=%.3e (threshold %.3e), tolerance used=%.3e, ', ...
             'calls=%d, total iterations=%d, L-scheme iteration=%d. %s.'], ...
            flag,relres,convergence.linear_true_relres(iterNL),10*tol_gmres, ...
            linear_info.tolerances(end),attempts,itTotal,iterNL,linear_info.reason);
    end

    % Back to the original ordering of the unknowns
    ui = zeros(size(b));
    ui(perm) = uip;
    u(inodes) = ui;

    % Relative increment in the M-norm
    du = u-u1;
    err = sqrt((du'*M*du)/max((u1'*M*u1),1e-12));
    convergence.relative_error(iterNL) = err;
    convergence.iterations_completed = iterNL;

    if iterNL == 1 || mod(iterNL,25)==0 || err <= eps1
        fprintf('  t=%.6g | L-scheme iteration %d | increment=%.3e | GMRES=%d | true relres=%.3e\n', ...
            time,iterNL,err,itTotal,convergence.linear_true_relres(iterNL));
    end
    if mod(iterNL,25)==0
        save_history(finalize_history(convergence),linear_options);
    end

    u1 = u;
end
catch ME
    convergence.status = 'FAILED';
    convergence.failure_id = ME.identifier;
    convergence.failure_message = ME.message;
    convergence = finalize_history(convergence);
    save_history(convergence,linear_options);
    rethrow(ME);
end
convergence.status = 'FINISHED';
convergence = finalize_history(convergence);
save_history(convergence,linear_options);

kappa_hist = kappa_hist(1:iterNL);

diagnostic.final_kappa = kappa_hist(end);
diagnostic.max_kappa   = max(kappa_hist);
diagnostic.mean_kappa  = mean(kappa_hist);
diagnostic.gmres_calls = gmres_calls;
diagnostic.gmres_it_avg = gmres_iter_sum/max(gmres_calls,1);
diagnostic.gmres_iter_history = gmres_iter_history;
diagnostic.gmres_flag_history = gmres_flag_history;
diagnostic.gmres_relres_history = gmres_relres_history;
diagnostic.lscheme_convergence = convergence;

if iterNL >= IterMaxNL
    warning('No convergence after %d iterations (increment=%e)', IterMaxNL,err);
end
end

function convergence = finalize_history(convergence)
n = convergence.iterations_attempted;
fields = {'relative_error','condition_number','gmres_iterations','gmres_flag','gmres_relres', ...
    'linear_true_relres','gmres_attempts','gmres_tolerance_used'};
for j = 1:numel(fields)
    convergence.(fields{j}) = convergence.(fields{j})(1:n);
end
convergence.converged = n > 0 && convergence.iterations_completed == n && ...
    isfinite(convergence.relative_error(end)) && ...
    convergence.relative_error(end) <= convergence.tolerance && ...
    ~strcmp(convergence.status,'FAILED');
if strcmp(convergence.status,'FINISHED')
    if convergence.converged
        convergence.status = 'CONVERGED';
    else
        convergence.status = 'NOT_CONVERGED';
    end
end
end

function save_history(convergence,linear_options)
% One file per time step, so that the iterations before a failure are kept.
if ~isfield(linear_options,'history_prefix') || isempty(linear_options.history_prefix)
    return;
end
prefix = linear_options.history_prefix;
folder = fileparts(prefix);
if ~isempty(folder) && ~isfolder(folder)
    mkdir(folder);
end
save([prefix '.mat'],'convergence');
iteration = (1:convergence.iterations_attempted)';
history = table(iteration, convergence.relative_error, convergence.gmres_iterations, ...
    convergence.gmres_flag, convergence.gmres_relres, convergence.linear_true_relres, ...
    convergence.condition_number, 'VariableNames', {'iteration','relative_increment', ...
    'gmres_iterations','gmres_flag','gmres_relres','true_relres','condition_number'});
writetable(history,[prefix '.csv']);
end
