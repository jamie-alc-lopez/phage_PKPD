function [par_res,y0_res] = generate_resistance(par,y0,to_mutate,f_mu_range,f_k_ads_range,res_IC)

%This function adds resistance mutants with specified functional changes to
%the simulation

par_res = par;

n_mutant = length(to_mutate);

%Check specified number of strains is sensible
if n_mutant > par.m || max(to_mutate) > par.m
    error('More resistant strains specified than extant species.')
end

%Select microbes to be mutated. This method works because the microbes are
%always first in the variable vector
%to_mutate = sort(randperm(par.m,n_mutant)','ascend');

%Update total species counts and ind
par_res.m = par_res.m + n_mutant;
par_res.t = par_res.t + n_mutant;
par_res.B_ind = [par_res.B_ind(1:par.m);true(n_mutant,1);par_res.B_ind(par.m+1:end)];
par_res.N_ind = [par_res.N_ind(1:par.m);false(n_mutant,1);par_res.N_ind(par.m+1:end)];
par_res.P_ind = [par_res.P_ind(1:par.m);false(n_mutant,1);par_res.P_ind(par.m+1:end)];

%Make variables to identify mutants and parents
par_res.mutant_ind = [par_res.mutant_ind(1:par.m);true(n_mutant,1)];
par_res.microbe_id = [par_res.microbe_id;par_res.microbe_id(to_mutate)];

%Update mu
mut_mu = par_res.mu(to_mutate,:);
par_res.f_mu = bounded_uniform(f_mu_range,n_mutant,1);
mut_mu = mut_mu.*(1 + repmat(par_res.f_mu,1,par_res.p));
par_res.mu = [par_res.mu; mut_mu];

%Update Y
par_res.Y = [par_res.Y; par_res.Y(to_mutate,:)];

%Update k_ads
mut_k_ads = par_res.k_ads(:,to_mutate);
par_res.f_k_ads = bounded_uniform(f_k_ads_range,n_mutant,1);
mut_k_ads = mut_k_ads.*(1 + repmat(par_res.f_k_ads',par_res.q,1));
par_res.k_ads = [par_res.k_ads, mut_k_ads];

%Update beta
par_res.beta = [par_res.beta, par_res.beta(:,to_mutate)];

%Update d and S
par_res.d = [par_res.d(1:par.m);par_res.d(to_mutate);par_res.d(par.m+1:end)];
par_res.S = [par_res.S(1:par.m);par_res.S(to_mutate);par_res.S(par.m+1:end)];

%Update initial conditions
y0_res = [y0(1:par.m),zeros(n_mutant,1)+res_IC,y0(par.m+1:end)];

end