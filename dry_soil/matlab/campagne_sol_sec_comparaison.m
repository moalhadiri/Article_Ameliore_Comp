function r = campagne_sol_sec_comparaison(idx)
% CAMPAGNE_SOL_SEC_COMPARAISON  Extends campagne_sol_sec.m:
% Newton, Picard (L = 0) and modified Picard (M = 0) on the dry soil case,
% and the Picard threshold test (Theorem 3). The runs of the L-scheme and of the
% modified L-scheme, already computed (folder resultats_sol_sec_mat), are not run again.
%
%   campagne_sol_sec_comparaison()        : prints the plan (64 runs)
%   campagne_sol_sec_comparaison(idx)     : runs number idx (Slurm array task)
%   campagne_sol_sec_comparaison('tout')  : runs the whole plan, one run after the other
%
% Same case, same parameters and same output format as campagne_sol_sec.m:
% a file sec_nx<nx>_tau<tau>_<method>_<parameter>.mat (structure r) in
% resultats_sol_sec/; the prefix "seuil_" marks the threshold test.
%   method 'N'  : Newton (solveNewtonSec), parameter 0
%   method 'L'  : parameter 0     -> Picard
%   method 'MS' : parameter 0     -> modified Picard; 0.01 -> modified L-scheme
plan = plan_comparaison();
if nargin < 1
    fprintf('%4s  %-8s %-4s %9s %6s %8s %6s\n','idx','etude','meth','parametre','h','tau','T');
    for c = 1:numel(plan)
        q = plan(c);
        fprintf('%4d  %-8s %-4s %9g 1/%-4d %8g %6g\n',c,q.etude,q.methode,q.par,q.nx-1,q.tau,q.T);
    end
    r = plan; return;
end
if ischar(idx) && strcmp(idx,'tout')
    for c = 1:numel(plan), campagne_sol_sec_comparaison(c); end
    r = []; return;
end
if ischar(idx), idx = str2double(idx); end
q = plan(idx);

eps1 = 1e-5; psi_ext = -100; psi_centre = -1;
outdir = fullfile(pwd,'resultats_sol_sec'); if ~isfolder(outdir), mkdir(outdir); end
nom = sprintf('sec_nx%d_tau%g_%s_%g',q.nx,q.tau,q.methode,q.par);
if strcmp(q.etude,'seuil'), nom = ['seuil_' nom]; end
fprintf('=== [%d] %s (maxit %d)\n',idx,nom,q.maxit);

opts = struct('tol_gmres',1e-10,'restart',200,'maxit_total',500,'ilu_droptol',1e-4, ...
              'reuseEvery',3,'maxit_nonlinear',q.maxit,'maxit_newton',q.maxit,'psiD',psi_ext);
[p,tmesh,pbx,pby,pbz] = kpde3dumsh(0,1,0,1,0,1,q.nx,q.nx,q.nx);
[up,ibcd] = initialisation_sol_sec(p,pbx,pby,pbz,psi_ext,psi_centre);
inodes = setdiff((1:size(p,1))',ibcd);
u_init = up;
nsteps = round(q.T/q.tau);
iterations = NaN(nsteps,1); increment_relatif_par_pas = cell(nsteps,1); residu_par_pas = cell(nsteps,1);
reussi = true; t_end = 0; cpu0 = cputime;
for n = 1:nsteps
    tm = n*q.tau;
    try
        if strcmp(q.methode,'N')
            [u,it,~,dg] = solveNewtonSec(1,p,tmesh,q.tau,ibcd,inodes,eps1,tm,up,3,4,opts);
            residu_par_pas{n} = dg.lscheme_convergence.residual_norm;
        else
            opts.mode = q.methode;
            [u,it,~,dg] = solveSolSec(q.par,p,tmesh,q.tau,ibcd,inodes,eps1,tm,up,3,4,opts);
        end
        increment_relatif_par_pas{n} = dg.lscheme_convergence.relative_error;
        ok = dg.lscheme_convergence.converged && it < q.maxit && all(isfinite(u));
    catch ME
        fprintf('  failed: %s\n',ME.message);
        it = q.maxit; ok = false;
    end
    iterations(n) = it;
    if ~ok, reussi = false; break; end
    up = u; t_end = tm;
end
cpu = cputime - cpu0;
v = iterations(~isnan(iterations));
% same structure r as campagne_sol_sec.m (plus the field etude)
r = struct('nx',q.nx,'h',1/(q.nx-1),'tau',q.tau,'T',q.T,'methode',q.methode,'parametre',q.par, ...
    'reussi',reussi,'t_end',t_end,'iterations_par_pas',iterations, ...
    'iterations_total',sum(v),'iterations_moyenne',mean(v), ...
    'iterations_max',max(v),'cpu_s',cpu,'psi_min',min(up),'psi_max',max(up),'etude',q.etude);
u_final = up; %#ok<NASGU>
save(fullfile(outdir,[nom '.mat']),'r','u_init','u_final','increment_relatif_par_pas','residu_par_pas','-v7.3');
fprintf('=== end [%d] %s: success=%d, it/step=%.2f, cpu=%.1f s\n',idx,nom,reussi,r.iterations_moyenne,cpu);
end

function plan = plan_comparaison()
plan = struct('etude',{},'methode',{},'par',{},'nx',{},'tau',{},'T',{},'maxit',{});
add = @(pl,et,m,par,nx,tau,T,mx) [pl struct('etude',et,'methode',m,'par',par, ...
      'nx',nx,'tau',tau,'T',T,'maxit',mx)];
nouvelles = { 'N',0,100 ; 'L',0,200 ; 'MS',0,1000 };   % Newton, Picard, modified Picard
% 1) spatial study: tau = 0.02 h, h = 1/4 ... 1/64   (tasks 1-15)
for nx = [5 9 17 33 65]
    for m = 1:3, plan = add(plan,'spatiale',nouvelles{m,1},nouvelles{m,2},nx,0.02,0.5,nouvelles{m,3}); end
end
% 2) temporal study: h = 1/16, tau = 0.1 ... 0.0125 h   (tasks 16-27)
for tau = [0.1 0.05 0.025 0.0125]
    for m = 1:3, plan = add(plan,'temporelle',nouvelles{m,1},nouvelles{m,2},17,tau,0.5,nouvelles{m,3}); end
end
% 3) L-scheme with L = sup theta' at h = 1/64   (task 28)
plan = add(plan,'spatiale','L',0.013512,65,0.02,0.5,1000);
% 4) Picard threshold: one step of length tau, Picard and modified L-scheme   (tasks 29-64)
for nx = [9 17 33]
    for tau = [0.5 1 2 5 10 20]
        plan = add(plan,'seuil','L',0,nx,tau,tau,300);
        plan = add(plan,'seuil','MS',0.01,nx,tau,tau,300);
    end
end
end
