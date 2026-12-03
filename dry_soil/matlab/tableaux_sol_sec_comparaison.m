function R = tableaux_sol_sec_comparaison(dossiers)
% TABLEAUX_SOL_SEC_COMPARAISON  Reads the dry soil results (previous and new runs)
% and writes the LaTeX rows of the tables cmp_spatial, cmp_temporel and cmp_seuil
% of the paper, in tables_sol_sec_comparaison.tex.
%   >> tableaux_sol_sec_comparaison
% Default: ../resultats_sol_sec_mat (L-scheme and modified L-scheme, already computed)
%              and ./resultats_sol_sec (Newton, Picard, modified Picard, threshold test).
if nargin < 1
    dossiers = {fullfile('..','resultats_sol_sec_mat'), fullfile(pwd,'resultats_sol_sec')};
end
R = struct('nx',{},'tau',{},'methode',{},'parametre',{},'reussi',{},'t_end',{}, ...
           'iterations_moyenne',{},'iterations_total',{},'cpu_s',{},'seuil',{});
for d = 1:numel(dossiers)
    f = dir(fullfile(dossiers{d},'*.mat'));
    for i = 1:numel(f)
        if strcmp(f(i).name,'resume_sol_sec.mat'), continue; end
        s = load(fullfile(dossiers{d},f(i).name),'r'); q = s.r;
        R(end+1) = struct('nx',q.nx,'tau',q.tau,'methode',q.methode,'parametre',q.parametre, ...
            'reussi',q.reussi,'t_end',q.t_end,'iterations_moyenne',q.iterations_moyenne, ...
            'iterations_total',q.iterations_total,'cpu_s',q.cpu_s, ...
            'seuil',startsWith(f(i).name,'seuil_')); %#ok<AGROW>
    end
end
M = { 'N',0,'Newton' ; 'L',0,'Picard ($L = 0$)' ; 'MS',0,'modified Picard ($M = 0$)' ; ...
      'L',0.009,'$L$--scheme ($L = 0.009$)' ; 'L',0.013512,'$L$--scheme ($L = \sup\theta''$)' ; ...
      'MS',0.01,'modified $L$--scheme ($M = 0.01$)' };
fid = fopen('tables_sol_sec_comparaison.tex','w');
fprintf(fid,'%% Table cmp_spatial (tau = 0.02)\n');
for m = 1:size(M,1)
    fprintf(fid,'%s',M{m,3});
    for nx = [5 9 17 33 65], fprintf(fid,' & %s',cellule(cherche(R,M{m,1},M{m,2},nx,0.02,false))); end
    fprintf(fid,' \\\\\n');
end
fprintf(fid,'\n%% Table cmp_temporel (h = 1/16)\n');
for m = 1:size(M,1)
    fprintf(fid,'%s',M{m,3});
    for tau = [0.1 0.05 0.025 0.0125], fprintf(fid,' & %s',cellule(cherche(R,M{m,1},M{m,2},17,tau,false))); end
    fprintf(fid,' \\\\\n');
end
fprintf(fid,'\n%% Table cmp_seuil (one step)\n');
for nx = [9 17 33]
    for m = [2 6]
        fprintf(fid,'$1/%d$ & %s',nx-1,strrep(M{m,3},' ($M = 0.01$)',''));
        for tau = [0.5 1 2 5 10 20]
            q = cherche(R,M{m,1},M{m,2},nx,tau,true);
            if isempty(q), s = '\tbd'; elseif q.reussi, s = sprintf('%d',q.iterations_total); else, s = '--'; end
            fprintf(fid,' & %s',s);
        end
        fprintf(fid,' \\\\\n');
    end
end
fclose(fid);
fprintf('Written: tables_sol_sec_comparaison.tex (%d runs read)\n',numel(R));
end

function q = cherche(R,meth,par,nx,tau,seuil)
k = find(strcmp({R.methode},meth) & abs([R.parametre]-par)<1e-12 & [R.nx]==nx & ...
         abs([R.tau]-tau)<1e-12 & [R.seuil]==seuil, 1, 'last');
if isempty(k), q = []; else, q = R(k); end
end

function s = cellule(q)
if isempty(q), s = '\tbd';
elseif q.reussi, s = sprintf('%.2f (%.1f)',q.iterations_moyenne,q.cpu_s);
else, s = '--';
end
end
