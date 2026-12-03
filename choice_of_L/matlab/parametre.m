function [Theta_SL,e_SL,Theta_AE,e_AE,Theta_LM,e_LM, Theta_MS,e_MS, ...
          alpha_0,Kr,K0,Theta_r,Theta_s, n,m,Ks] = parametre(interactif)
% PARAMETRE  Parameters of the swelling clay (Table 6 of the paper):
% van Genuchten-Mualem laws and Braudeau's shrinkage curve.
% The argument is kept for compatibility with older calls and is not used.

% ========= Reference sample (swelling clay, Senegal River) =========
Theta_r = 0.0;
Theta_s = 1.26;
alpha_0 = 0.0262;
n       = 2.088;
Ks      = 0.0095;
m       = 1 - 1./n;

Theta_SL = 0.191;   e_SL = 0.32;    % shrinkage limit (water content, void ratio)
Theta_AE = 0.37;    e_AE = 0.42;    % air entry
Theta_LM = 1.15;    e_LM = 1.221;   % limit of the macroporosity contribution
Theta_MS = 1.195;   e_MS = 1.276;   % maximum swelling
Kr = 1.039; K0 = 1.134;             % slopes of the main and structural shrinkage
end
