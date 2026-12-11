function [yss_trim,par_trim] = trim_ecosystem(yss,par,threshold)

%This script takes an assembled ecosystem and trims the extinct phage and 
%bacterial components to allow for more efficient perturbation runs

%Requires column vector input
if ~iscolumn(yss)
    yss = yss';
end

par_trim = par;

%Intermediate used vectors to construct new par
live_B_ind = (yss > threshold) & par.B_ind;
live_P_ind = (yss > threshold) & par.P_ind;
live_tot_ind = live_B_ind | live_P_ind | par.N_ind;
trunc_live_B_ind = live_B_ind(1:par.m);
trunc_live_P_ind = live_P_ind(par_trim.m+par_trim.p+1:end);

%Build new microbe identifier vectors
par_trim.microbe_id = par_trim.microbe_id(trunc_live_B_ind);
par_trim.mutant_ind = par_trim.mutant_ind(trunc_live_B_ind);

%Build the new interaction matrices
par_trim.mu = par_trim.mu(live_B_ind,:);
par_trim.Y = par_trim.Y(live_B_ind,:);
par_trim.k_ads = par_trim.k_ads(trunc_live_P_ind,trunc_live_B_ind);
par_trim.beta = par_trim.beta(trunc_live_P_ind,trunc_live_B_ind);
par_trim.d = par_trim.d(live_tot_ind);
par_trim.S = par_trim.S(live_tot_ind);

%Specify new # of state variables
par_trim.m = sum(live_B_ind);
par_trim.q = sum(live_P_ind);
par_trim.t = par_trim.m + par_trim.p + par_trim.q;

%New trimmed steady-state
yss_trim = yss(live_tot_ind);

%New indexing vectors
par_trim.B_ind = false(par_trim.t,1);
par_trim.N_ind = false(par_trim.t,1);
par_trim.P_ind = false(par_trim.t,1);
par_trim.B_ind(1:par_trim.m) = true;
par_trim.N_ind(par_trim.m+1:par_trim.m+par_trim.p) = true;
par_trim.P_ind(par_trim.m+par_trim.p+1:end) = true;

end
