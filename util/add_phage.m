function [par_inv,y0_inv] = add_phage(par,y0,hpar,target_ind,inv_pop)

%This function adds phage to an ecosystem
par_inv = par;
y0_inv = y0;

%Update tracking variables and indices
par_inv.B_ind(end+1) = false;
par_inv.N_ind(end+1) = false;
par_inv.P_ind(end+1) = true;
par_inv.q = par_inv.q + 1;
par_inv.t = par_inv.t + 1;

%Add dilution and migration rates
par_inv.d(end+1) = bounded_uniform(hpar.d_range,1,1);
par_inv.S(end+1) = bounded_uniform(hpar.ex_nihilo_range,1,1);

%If no phage currently exist, add in k_ads and beta, else add a row for the new
%virus
if isempty(par_inv.k_ads)
    par_inv.k_ads = zeros(par_inv.q,par_inv.m);
    par_inv.beta = zeros(par_inv.q,par_inv.m);
else
    par_inv.k_ads(end+1,:) = zeros(1,par_inv.m);
    par_inv.beta(end+1,:) = zeros(1,par_inv.m);
end

%Add in infection coefficients and rates
n_targets = length(target_ind);
compressed_k_ads = bounded_uniform(hpar.phage_budget_range,1,1)...
    .*randfixedsum(n_targets,1,1,0,1)';
compressed_beta = bounded_uniform(hpar.phage_yield_range,1,n_targets);

par_inv.k_ads(end,target_ind) = compressed_k_ads;
par_inv.beta(end,target_ind) = compressed_beta;

%Add initial abundance
y0_inv(end+1) = inv_pop;

end