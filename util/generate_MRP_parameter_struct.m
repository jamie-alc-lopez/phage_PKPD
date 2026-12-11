function [par,y0] = generate_MRP_parameter_struct(hpar)

%By default, randomize initial conditions
if ~isfield(hpar,'fixed_init')
    hpar.fixed_init = 0;
end

%By default, no growth-depenent lysis
if ~isfield(hpar,'gdl')
    hpar.gdl = 0;
    hpar.saturating_gdl = 0;
end

%By default, linear microbial growth
if ~isfield(hpar,'sat_growth')
    hpar.sat_growth = false;
    hpar.K_range = [1 1];
end

%Parameters for saturation and growth-dependent lysis
par.sat_growth = hpar.sat_growth;
par.bi_sat_lysis = hpar.bi_sat_lysis;
par.gdl = hpar.gdl;
par.saturating_gdl = hpar.saturating_gdl;

%Counting parameters
par.m = hpar.m;%number of microbe species
par.p = hpar.p;%number of resource types
par.q = hpar.q;%number of phage species
par.t = par.m+par.p+par.q; %total state variables
par.m_eff = hpar.m_eff;
par.p_eff = hpar.p_eff;

%Generate parameter indices
par.B_ind = false(par.t,1);
par.N_ind = par.B_ind;
par.P_ind = par.B_ind; 
par.B_ind(1:par.m) = true;
par.N_ind(par.m+1:par.m+par.p) = true;
par.P_ind(par.m+par.p+1:end) = true;

%Microbe type indices
par.mutant_ind = false(par.m,1);
par.microbe_id = (1:par.m)';


%Microbe strategies and yields
if par.p_eff == 1
    compressed_mu = bounded_uniform(hpar.microbe_budget_range,par.m,1);
else
    compressed_mu = bounded_uniform(hpar.microbe_budget_range,par.m,1).*randfixedsum(par.p_eff,par.m,1,0,1)';
end
compressed_Y = bounded_uniform(hpar.microbe_yield_range,par.m,par.p_eff);
par.mu = zeros(par.m,par.p);
par.Y = zeros(par.m,par.p);
for i = 1:par.m
    utilization_i = randperm(par.p,par.p_eff);
    par.mu(i,utilization_i) = compressed_mu(i,:);
    par.Y(i,utilization_i) = compressed_Y(i,:);
end
par.K = bounded_uniform(hpar.K_range,par.p,1);


%Fill in the phage strategies and yields
if par.m_eff == 1
    compressed_k_ads = bounded_uniform(hpar.phage_budget_range,par.q,1);
else
    compressed_k_ads = bounded_uniform(hpar.phage_budget_range,par.q,1).*randfixedsum(par.m_eff,par.q,1,0,1)';
end

compressed_beta = bounded_uniform(hpar.phage_yield_range,par.q,par.m_eff);
par.k_ads = zeros(par.q,par.m);
par.beta = zeros(par.q,par.m);
for i = 1:par.q
    utilization_i = randperm(par.m,par.m_eff);
    par.k_ads(i,utilization_i) = compressed_k_ads(i,:);
    par.beta(i,utilization_i) = compressed_beta(i,:);
end

%Dilution rates, supply rates
par.d = bounded_uniform(hpar.d_range,par.t,1); %vector of dilution/death rates, m+p+q
par.S = zeros(par.t,1); %nutrient input rates

%generate resource distribution based 
if strcmp(hpar.S_dist,'uniform')
    par.S(par.N_ind) = bounded_uniform(hpar.S_range,par.p,1);
elseif (strcmp(hpar.S_dist,'lognormal'))
    S_var = hpar.S_mean^2.*(exp(hpar.S_logstd^2)-1);
    S_logmean = log(hpar.S_mean^2/sqrt(S_var + hpar.S_mean^2));
    par.S(par.N_ind) = lognrnd(S_logmean,hpar.S_logstd,par.p,1);
end

%Add in migration rates
par.S(par.P_ind | par.B_ind) = bounded_uniform(hpar.ex_nihilo_range,par.m+par.q,1);

%Initial conditions
if hpar.fixed_init
    y0 = 0.5*ones(par.t,1);
else
    y0 = rand(par.t,1);
end

y0(par.P_ind | par.B_ind) = 1e-2*y0(par.P_ind | par.B_ind)/(par.m + par.q);

y0(par.P_ind,:) = y0(par.P_ind,:)*hpar.phage_present; 
par.S(par.P_ind) = par.S(par.P_ind)*hpar.phage_present;


end