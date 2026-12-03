function [u1, iterNL, kappa_hist, cond_diagnostic] = solveSolSec( ...
    Mstab,p,t,k,ibcd,inodes,eps1,time,up,test_id,test_cond,linear_options)
% SOLVESOLSEC  One time step of the dry soil case.
%   linear_options.mode = 'L' : L-scheme with constant L (L = 0 gives the Picard scheme);
%   linear_options.mode = 'MS': modified L-scheme, L = max(theta' + M*tau, 2*M*tau)
%                               (M = 0 gives the modified Picard scheme).
%   Stops when the relative increment in the L2(M) norm is below eps1.

% Default values, so that older calls still work
if nargin < 12
    linear_options = struct( ...
        'tol_gmres',    1e-6, ...
        'restart',     500, ...
        'maxit_total',  500, ...
        'ilu_droptol',  1e-3, ...
        'reuseEvery',   3);
end

% Modified L-scheme; coefficients and gradient terms as in the original code.
% Zero Dirichlet lifting at the interior unknowns.
% Dry soil case: the Dirichlet value and the stabilization are passed in linear_options.
psiD = -5; if isfield(linear_options,'psiD'), psiD = linear_options.psiD; end
mode_stab = 'MS'; if isfield(linear_options,'mode'), mode_stab = linear_options.mode; end
u0 = zeros(size(up));
u0(ibcd) = psiD;
ubcd = u0;

M = kpde3dmass(p,t,1);

err = 1;
iterNL = 0;
IterMaxNL = 1000;
if isfield(linear_options,'maxit_nonlinear'), IterMaxNL = linear_options.maxit_nonlinear; end

kappa_hist = zeros(IterMaxNL,1);

u1 = up;
u = up;
u(ibcd) = psiD;

% GMRES + ILU settings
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

% GMRES statistics
gmres_iter_sum = 0;
gmres_calls = 0;
gmres_iter_history = {};
gmres_flag_history = {};
gmres_relres_history = {};

% Diagnostics only: the stopping criterion and the iterations are not affected.
convergence = struct('time',time,'tolerance',eps1, ...
    'criterion','sqrt((du''*M*du)/max(u_previous''*M*u_previous,1e-12))', ...
    'iterations_attempted',0,'iterations_completed',0, ...
    'relative_error',NaN(IterMaxNL,1),'conditionnement',NaN(IterMaxNL,1), ...
    'gmres_iterations',NaN(IterMaxNL,1),'gmres_flag',NaN(IterMaxNL,1), ...
    'gmres_relres',NaN(IterMaxNL,1),'status','RUNNING', ...
    'failure_id','','failure_message','');
convergence.stabilisation_min = NaN(IterMaxNL,1);
convergence.stabilisation_max = NaN(IterMaxNL,1);
convergence.linear_true_relres = NaN(IterMaxNL,1);
convergence.gmres_attempts = NaN(IterMaxNL,1);
convergence.gmres_tolerance_used = NaN(IterMaxNL,1);
convergence.gmres_attempt_history = cell(IterMaxNL,1);

try
while err > eps1 && iterNL < IterMaxNL
    iterNL = iterNL + 1;
    convergence.iterations_attempted = iterNL;

    % Modified L-scheme matrix
    if strcmp(mode_stab,'L')
        L_nodal = Mstab*ones(size(u));                    % L-scheme, constant L
    else
        L_nodal = max(dtheta_vg(u)+Mstab*k,2*Mstab*k);    % Modified L-scheme
    end
    ML = kpde3dmass(p,t,L_nodal);
    convergence.stabilisation_min(iterNL) = min(L_nodal);
    convergence.stabilisation_max(iterNL) = max(L_nodal);
    Rp = kpde3drgd(p,t,a0(u,t),a0(u,t),a3(u,t));

    nux = a2(u,p,t);
    nuz = a4(u,p,t);
    D = kpde3div(p,t,nux,nux,nuz);

    fh = fex(p(:,1),p(:,2),p(:,3),time,test_id,Mstab);

    b      = kpde3drhs(p,t,fh);
    b1     = kpde3drhs(p,t,a5(u,p,t));
    b_vg_0 = kpde3drhs(p,t,theta_vg(up));
    b_vg_1 = kpde3drhs(p,t,theta_vg(u));

    b = k*b + k*b1 + ML*u + b_vg_0 - b_vg_1;
    A = ML + k*(Rp + D);

    % Boundary conditions: unchanged
    b = b - A*ubcd;

    b(ibcd) = [];
    A(:,ibcd) = [];
    A(ibcd,:) = [];

    % Condition number
    if iterNL == 1
        kappa = condest(A);
    else
        kappa = kappa_hist(iterNL-1);
    end

    kappa_hist(iterNL) = kappa;
    convergence.conditionnement(iterNL) = kappa;

    % Rebuild the preconditioner every reuseEvery iterations
    if isempty(perm) || mod(iterNL-1,reuseEvery) == 0 || isempty(Lpre)
        perm = amd(A);
        Ap = A(perm,perm);

        [Lpre,Upre] = ilu(Ap,opts_ilu);
    else
        Ap = A(perm,perm);
    end

    bp = b(perm);

    % GMRES/ILU solve; tighter tolerance if the true residual requires it.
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
    convergence.gmres_attempt_history{iterNL} = linear_info;

    for attempt = 1:attempts
        index = gmres_calls+attempt;
        gmres_iter_history{index} = linear_info.iterations(attempt);
        gmres_flag_history{index} = linear_info.flags(attempt);
        gmres_relres_history{index} = linear_info.relres(attempt);
    end
    convergence.gmres_iterations(iterNL) = itTotal;
    convergence.gmres_flag(iterNL) = flag;
    convergence.gmres_relres(iterNL) = relres;

    gmres_calls = gmres_calls+attempts;
    gmres_iter_sum = gmres_iter_sum+itTotal;

    % Report the failure to the calling try/catch
    if ~linear_info.accepted
        error('solveLmodifie:GMRESFailure', ...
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

    % Relative L2(M) error: stopping criterion
    du = u-u1;

    err = sqrt((du'*M*du)/max((u1'*M*u1),1e-12));
    convergence.relative_error(iterNL) = err;
    convergence.iterations_completed = iterNL;

    if iterNL == 1 || mod(iterNL,25)==0 || err <= eps1
        fprintf('  t=%.6g | L-scheme iteration=%d | increment=%.3e | GMRES=%d | relres=%.3e | Lnodal=[%.3e,%.3e]\n', ...
            time,iterNL,err,itTotal,convergence.linear_true_relres(iterNL), ...
            min(L_nodal),max(L_nodal));
    end
    if mod(iterNL,25)==0
        sauvegarder_convergence(finaliser_convergence(convergence),linear_options);
    end

    u1 = u;
end
catch ME
    convergence.status = 'FAILED';
    convergence.failure_id = ME.identifier;
    convergence.failure_message = ME.message;
    convergence = finaliser_convergence(convergence);
    sauvegarder_convergence(convergence,linear_options);
    rethrow(ME);
end
convergence.status = 'FINISHED';
convergence = finaliser_convergence(convergence);
sauvegarder_convergence(convergence,linear_options);

kappa_hist = kappa_hist(1:iterNL);

cond_diagnostic.final_kappa = kappa_hist(end);
cond_diagnostic.max_kappa   = max(kappa_hist);
cond_diagnostic.mean_kappa  = mean(kappa_hist);

cond_diagnostic.gmres_calls = gmres_calls;
cond_diagnostic.gmres_it_avg = gmres_iter_sum/max(gmres_calls,1);
cond_diagnostic.gmres_iter_history = gmres_iter_history;
cond_diagnostic.gmres_flag_history = gmres_flag_history;
cond_diagnostic.gmres_relres_history = gmres_relres_history;
cond_diagnostic.lscheme_convergence = convergence;

if iterNL >= IterMaxNL
    warning('No convergence after %d iterations (err=%e)', ...
            IterMaxNL,err);
end

end

function convergence = finaliser_convergence(convergence)
n = convergence.iterations_attempted;
fields = {'relative_error','conditionnement','gmres_iterations','gmres_flag','gmres_relres', ...
    'stabilisation_min','stabilisation_max','linear_true_relres','gmres_attempts', ...
    'gmres_tolerance_used','gmres_attempt_history'};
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

function sauvegarder_convergence(convergence,linear_options)
% One file per time step, so the iterations before a failure are kept too.
if ~isfield(linear_options,'convergence_output_prefix') || ...
        isempty(linear_options.convergence_output_prefix)
    return;
end
prefix = linear_options.convergence_output_prefix;
folder = fileparts(prefix);
if ~isempty(folder) && ~isfolder(folder)
    mkdir(folder);
end
save([prefix '.mat'],'convergence');
iteration = (1:convergence.iterations_attempted)';
time = repmat(convergence.time,size(iteration));
relative_error = convergence.relative_error;
tolerance = repmat(convergence.tolerance,size(iteration));
gmres_iterations = convergence.gmres_iterations;
gmres_flag = convergence.gmres_flag;
gmres_relres = convergence.gmres_relres;
conditionnement = convergence.conditionnement;
status = repmat({convergence.status},size(iteration));
stabilisation_min = convergence.stabilisation_min;
stabilisation_max = convergence.stabilisation_max;
linear_true_relres = convergence.linear_true_relres;
gmres_attempts = convergence.gmres_attempts;
gmres_tolerance_used = convergence.gmres_tolerance_used;
historique = table(stabilisation_min,stabilisation_max,linear_true_relres, ...
    gmres_attempts,gmres_tolerance_used,time,iteration,relative_error,tolerance, ...
    gmres_iterations,gmres_flag,gmres_relres,conditionnement,status);
writetable(historique,[prefix '.csv']);
end
