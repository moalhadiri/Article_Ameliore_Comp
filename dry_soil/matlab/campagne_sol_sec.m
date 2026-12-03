function resume = campagne_sol_sec(etude)
% Dry soil campaign: L-scheme (constant L) and modified L-scheme.
%   etude = 'spatiale'   : tau = 0.02 h, h = 1/4 ... 1/32 (and 1/64 for two schemes)
%   etude = 'temporelle' : h = 1/16, tau = 0.1, 0.05, 0.025, 0.0125 h
%   etude = 'toutes'     : both studies (default)
% One .mat file per run in resultats_sol_sec/, and resume_sol_sec.mat.
if nargin < 1, etude = 'toutes'; end
T = 0.5; eps1 = 1e-5; psi_ext = -100; psi_centre = -1;
methodes = { 'L',0.006756 ; 'L',0.007 ; 'L',0.008 ; 'L',0.009 ; 'L',0.013512 ; ...
             'MS',0.01 ; 'MS',0.1 };
plan = {};
if any(strcmp(etude,{'spatiale','toutes'}))
    for m = 1:size(methodes,1)
        for nx = [5 9 17 33], plan(end+1,:) = {nx,0.02,methodes{m,1},methodes{m,2}}; end %#ok<AGROW>
    end
    plan(end+1,:) = {65,0.02,'L',0.009}; plan(end+1,:) = {65,0.02,'MS',0.01};
end
if any(strcmp(etude,{'temporelle','toutes'}))
    for m = 1:size(methodes,1)
        for tau = [0.1 0.05 0.025 0.0125], plan(end+1,:) = {17,tau,methodes{m,1},methodes{m,2}}; end %#ok<AGROW>
    end
end
outdir = fullfile(pwd,'resultats_sol_sec'); if ~isfolder(outdir), mkdir(outdir); end
opts = struct('tol_gmres',1e-10,'restart',200,'maxit_total',500,'ilu_droptol',1e-4, ...
              'reuseEvery',3,'maxit_nonlinear',1000,'psiD',psi_ext);
resume = struct([]);
for c = 1:size(plan,1)
    [nx,tau,mode,par] = plan{c,:};
    nom = sprintf('sec_nx%d_tau%g_%s_%g',nx,tau,mode,par);
    fprintf('=== %s\n',nom);
    [p,tmesh,pbx,pby,pbz] = kpde3dumsh(0,1,0,1,0,1,nx,nx,nx);
    [up,ibcd] = initialisation_sol_sec(p,pbx,pby,pbz,psi_ext,psi_centre);
    inodes = setdiff((1:size(p,1))',ibcd);
    u_init = up;
    nsteps = round(T/tau);
    iterations = NaN(nsteps,1); reussi = true; t_end = 0;
    opts.mode = mode; cpu0 = cputime;
    for n = 1:nsteps
        tm = n*tau;
        try
            [u,it,~,diag] = solveSolSec(par,p,tmesh,tau,ibcd,inodes,eps1,tm,up,3,4,opts);
            ok = diag.lscheme_convergence.converged && it < 1000 && all(isfinite(u));
        catch
            it = 1000; ok = false;
        end
        iterations(n) = it;
        if ~ok, reussi = false; break; end
        up = u; t_end = tm;
    end
    cpu = cputime-cpu0;
    r = struct('nx',nx,'h',1/(nx-1),'tau',tau,'T',T,'methode',mode,'parametre',par, ...
        'reussi',reussi,'t_end',t_end,'iterations_par_pas',iterations, ...
        'iterations_total',sum(iterations(~isnan(iterations))), ...
        'iterations_moyenne',mean(iterations(~isnan(iterations))), ...
        'iterations_max',max(iterations),'cpu_s',cpu,'psi_min',min(up),'psi_max',max(up));
    u_final = up; %#ok<NASGU>
    save(fullfile(outdir,[nom '.mat']),'r','p','tmesh','u_init','u_final','-v7.3');
    resume = [resume r]; %#ok<AGROW>
    save(fullfile(outdir,'resume_sol_sec.mat'),'resume');
end
end
