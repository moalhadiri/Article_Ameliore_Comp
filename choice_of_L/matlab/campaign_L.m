function campaign_L(mode)
% Campaign on the choice of L for the L-scheme (Section 5.5.1).
%
%   campaign_L('check')     small checks before the campaign
%   campaign_L('spatial')   one run of the spatial study  (tau = 0.02, h = 1/4 ... 1/64)
%   campaign_L('temporal')  one run of the temporal study (h = 1/32, tau = 0.1 ... 0.0125)
%   campaign_L('summary')   collects the 36 runs in summary.csv
%
% A run is selected by the environment variables HPC_L_INDEX (1..4) and
% HPC_CASE_INDEX (1..5 in space, 1..4 in time); HPC_RUN_ID names the
% campaign folder. run_cluster_slurm.sh sets them for a Slurm job array.
%
% Example on a workstation (L = 0.007, h = 1/8):
%   setenv('HPC_RUN_ID','test'); setenv('HPC_L_INDEX','1');
%   setenv('HPC_CASE_INDEX','2'); campaign_L('spatial')

if nargin == 0, mode = 'spatial'; end
project_dir = fileparts(mfilename('fullpath'));
addpath(project_dir);
settings = campaign_settings();
if strcmp(mode,'check')
    check_campaign();
    return;
end
run_id = getenv('HPC_RUN_ID');
assert(~isempty(regexp(run_id,'^[A-Za-z0-9_-]+$','once')), ...
    'Set HPC_RUN_ID (letters, digits, dashes or underscores).');
root_dir = fullfile(project_dir,'results',['campaign_' run_id]);
assert(any(strcmp(mode,{'spatial','temporal','summary'})),'Unknown mode.');
L_values = settings.L_values;
if strcmp(mode,'summary')
    collect_runs(root_dir,L_values);
    return;
end
li = env_index('HPC_L_INDEX',numel(L_values));
[denominators,tau_values] = study_levels(mode);
ci = env_index('HPC_CASE_INDEX',numel(tau_values));

config = struct('mode',mode,'L',L_values(li),'L_index',li,'case_index',ci, ...
    'nx',denominators(ci)+1,'h',1/denominators(ci),'tau',tau_values(ci), ...
    'T',settings.full_T,'eps1',settings.eps1,'test_id',3,'test_cond',4);
config.linear_options = settings.linear_options;
config.residual_tolerance = settings.residual_tolerance;
config.boundary_value = settings.boundary_value;
config.job_id = getenv('SLURM_JOB_ID');
config.array_task_id = getenv('SLURM_ARRAY_TASK_ID');
config.node = getenv('SLURMD_NODENAME');
config.matlab_version = version;
config.run_id = run_id;

output_dir = case_folder(root_dir,config.L,mode,ci,denominators(ci));
assert(~isfile(fullfile(output_dir,'result.mat')), ...
    'This run already exists: use a new HPC_RUN_ID to run it again.');
if ~isfolder(output_dir), mkdir(output_dir); end
save(fullfile(output_dir,'configuration.mat'),'config');
diary(fullfile(output_dir,'run.log'));
cleanup_diary = onCleanup(@() diary('off')); %#ok<NASGU>
rng(0);
fprintf('L-scheme: %s study, L=%.6g, h=1/%d, tau=%.6g, T=%.4g\n', ...
    mode,config.L,denominators(ci),config.tau,config.T);
fprintf('Results: %s\n',output_dir);
run_case(config,output_dir);
end

function value = env_index(name,upper_bound)
value = str2double(getenv(name));
assert(isscalar(value) && isfinite(value) && value==fix(value) && ...
    value>=1 && value<=upper_bound,'%s must lie in 1..%d.',name,upper_bound);
end

function [denominators,tau_values] = study_levels(mode)
if strcmp(mode,'spatial')
    denominators = [4 8 16 32 64];
    tau_values = 0.02*ones(1,5);
else
    denominators = 32*ones(1,4);
    tau_values = 0.1*2.^(1-(1:4));
end
end

function path = case_folder(root_dir,L,mode,ci,denominator)
if strcmp(mode,'spatial'), label = sprintf('h_1_%d',denominator);
else, label = sprintf('tau_level_%d',ci); end
path = fullfile(root_dir,sprintf('L_%.6g',L),mode,label);
end

function run_case(config,output_dir)
% The CPU time covers the mesh, the initialization, the time loop and the
% storage of the solutions.
clock_start = tic;
cpu_start = cputime;
nsteps = round(config.T/config.tau);
assert(abs(nsteps*config.tau-config.T) < 1e-12,'T/tau must be an integer.');

record = struct('config',config,'status','FAILED','time_reached',0, ...
    'steps_planned',nsteps,'steps_completed',0,'unknown_count',NaN, ...
    'failure_message','');
record.Lscheme_iterations = NaN(nsteps,1);
record.gmres_mean_per_step = NaN(nsteps,1);
record.condition_number = NaN(nsteps,1);
record.residual = NaN(nsteps,1);
record.psi_min = NaN(nsteps,1);
record.psi_max = NaN(nsteps,1);
gmres_iters = [];
failure = [];
try
    [p,tmesh,~,~,pbz] = kpde3dumsh(0,1,0,1,0,1,config.nx,config.nx,config.nx);
    [up,ibcd] = initial_condition(p,pbz);
    inodes = setdiff((1:size(p,1))',ibcd);
    record.unknown_count = numel(inodes);
    time_history = (0:nsteps)'*config.tau;
    time_history(end) = config.T;
    solutions_dir = fullfile(output_dir,'solutions');
    mkdir(solutions_dir);
    u = up; tm = 0;
    save(fullfile(solutions_dir,'solution_t0.0000.mat'),'p','tmesh','u','tm','-v7.3');
    for step = 1:nsteps
        tm = time_history(step+1);
        lastwarn('');
        options = config.linear_options;
        options.history_prefix = fullfile(output_dir,'iterations',sprintf('step_%04d',step));
        [candidate,n_iter,kappa,diagnostic] = solve_Lscheme( ...
            config.L,p,tmesh,config.tau,ibcd,inodes,config.eps1, ...
            tm,up,config.test_id,config.test_cond,options);
        [warn_msg,~] = lastwarn;

        % A step is accepted only if the L-scheme has converged, the
        % solution is finite and the nonlinear residual is small.
        if ~diagnostic.lscheme_convergence.converged || n_iter >= 1000 || ...
                any(~isfinite(candidate)) || any(~isfinite(kappa)) || any(kappa > 1e20) || ...
                contains(warn_msg,'Matrix is close to singular') || ...
                contains(warn_msg,'badly scaled')
            error('campaign:NonConvergence', ...
                'Step rejected at t=%.6f (%d L-scheme iterations). %s',tm,n_iter,warn_msg);
        end
        res = nonlinear_residual(candidate,up,p,tmesh,config.tau,inodes);
        if ~isfinite(res) || res > config.residual_tolerance
            error('campaign:Residual', ...
                'Small increment but nonlinear residual too large: %.3e > %.3e.', ...
                res,config.residual_tolerance);
        end

        up = candidate; u = up;
        record.time_reached = tm;
        record.steps_completed = step;
        record.Lscheme_iterations(step) = n_iter;
        record.gmres_mean_per_step(step) = diagnostic.gmres_it_avg;
        record.condition_number(step) = kappa(1);
        record.residual(step) = res;
        record.psi_min(step) = min(u);
        record.psi_max(step) = max(u);
        gmres_iters = [gmres_iters; cell2mat(diagnostic.gmres_iter_history(:))]; %#ok<AGROW>

        % Solutions every 0.1 and at the final time
        if abs(tm/0.1-round(tm/0.1)) < 1e-10 || step == nsteps
            save(fullfile(solutions_dir,sprintf('solution_t%.4f.mat',tm)), ...
                'p','tmesh','u','tm','-v7.3');
        end
        fprintf('Step %d/%d: t=%.6f, L-scheme=%d, mean GMRES=%.2f, condest=%.3e, residual=%.3e\n', ...
            step,nsteps,tm,n_iter,diagnostic.gmres_it_avg,kappa(1),res);
    end
    record.status = 'SUCCESS';
catch ME
    failure = ME;
    record.failure_message = getReport(ME,'extended','hyperlinks','off');
    fprintf(2,'%s\n',record.failure_message);
end

% Statistics over the accepted steps
it = record.Lscheme_iterations(isfinite(record.Lscheme_iterations));
record.Lscheme_mean = mean(it);
record.Lscheme_max = max([it; NaN]);
record.Lscheme_first_step = record.Lscheme_iterations(1);
record.GMRES_mean = mean(gmres_iters);   % over all GMRES calls
record.condition_max = max(record.condition_number,[],'omitnan');
record.CPU_seconds = cputime-cpu_start;
record.elapsed_seconds = toc(clock_start);
save(fullfile(output_dir,'result.mat'),'record');

steps = (1:nsteps)';
per_step = table(steps,min(steps*config.tau,config.T),record.Lscheme_iterations, ...
    record.gmres_mean_per_step,record.condition_number,record.residual, ...
    record.psi_min,record.psi_max,'VariableNames',{'step','time','Lscheme_iterations', ...
    'gmres_mean','condition_number','nonlinear_residual','psi_min','psi_max'});
writetable(per_step,fullfile(output_dir,'time_steps.csv'));

fprintf('%s: t=%.4g, mean L-scheme iterations=%.2f (max %d), mean GMRES=%.2f, CPU=%.1f s\n', ...
    record.status,record.time_reached,record.Lscheme_mean,record.Lscheme_max, ...
    record.GMRES_mean,record.CPU_seconds);
if ~isempty(failure)
    rethrow(failure);   % Slurm must report the run as FAILED
end
end

function collect_runs(root_dir,L_values)
assert(isfolder(root_dir),'Campaign not found: %s',root_dir);
rows = {};
for li = 1:numel(L_values)
    for mode_cell = {'spatial','temporal'}
        mode = mode_cell{1};
        [denominators,tau_values] = study_levels(mode);
        for ci = 1:numel(tau_values)
            file = fullfile(case_folder(root_dir,L_values(li),mode,ci,denominators(ci)),'result.mat');
            if ~isfile(file)
                rows(end+1,:) = {L_values(li),mode,1/denominators(ci),tau_values(ci), ...
                    'MISSING',NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN}; %#ok<AGROW>
                continue;
            end
            r = load(file,'record'); r = r.record;
            rows(end+1,:) = {L_values(li),mode,1/denominators(ci),tau_values(ci), ...
                r.status,r.time_reached,r.unknown_count,r.Lscheme_mean,r.Lscheme_max, ...
                r.Lscheme_first_step,r.GMRES_mean,r.condition_max,r.CPU_seconds}; %#ok<AGROW>
        end
    end
end
summary = cell2table(rows,'VariableNames',{'L','study','h','tau','status', ...
    'time_reached','unknowns','Lscheme_mean','Lscheme_max','Lscheme_first_step', ...
    'GMRES_mean','condition_max','CPU_seconds'});
writetable(summary,fullfile(root_dir,'summary.csv'));
disp(summary);
done = strcmp(summary.status,'SUCCESS');
fprintf('Runs that reached T = 0.5: %d/%d\n',sum(done),height(summary));
end
