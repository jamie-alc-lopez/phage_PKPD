function dMRP = MRP_RHS_log(t,MRP_var,par)

%This function computes the RHS for the logarithmic model

%Extract state variables
log_B = MRP_var(par.B_ind);
log_N = MRP_var(par.N_ind);
log_P = MRP_var(par.P_ind);

%Get linear versions
B = exp(log_B);
N = exp(log_N);
P = exp(log_P);

%If we are below the ctuff
B(B == 0) = 1e-300;
N(N == 0) = 1e-300;
P(P == 0) = 1e-300;

%Compute dilution
dMRP_mat_dilution = -par.d;

%Compute influx
if sum(par.S > 0) == 0
    dMRP_mat_influx = zeros(par.t,1);
else
    dMRP_mat_influx = par.S./[B;N;P];
end

%Define microbial growth function
if par.sat_growth
    g_fun_microbe = @(x,K) x./(x + K);
else
    g_fun_microbe = @(x,K) x;
end
%
% Phage growth function
tile_B = @(x) repmat(x',par.q,1);
tile_P = @(x) repmat(x,1,par.m);
if isempty(P)
    g_fun_phage = @(x,y) 0;
else
    if par.bi_sat_lysis
        g_fun_phage = @(x,y) 1./(1 + tile_P(y)./par.h_P + tile_B(x)./par.h_B);
    else
        g_fun_phage = @(x,y) 1;
    end
end

%Define growth-rate dependence function for growth-dependent lysis
if par.gdl
    if par.saturating_gdl %(currently fixed Kg)
        gdl_fun = @(x) x./(0.5+x);
    else
        gdl_fun = @(x) x;
    end
end

dMRP_mat_growth = zeros(size(MRP_var));
dMRP_mat_consumption = zeros(size(MRP_var));

%Compute bacterial growth
M_growth_rate = (par.mu.*par.Y)*g_fun_microbe(N,par.K);
dMRP_mat_growth(par.B_ind) = M_growth_rate;

%Compute phage growth
if par.gdl %If growth-dependent lysis, scale by bacterial growth
    dMRP_mat_growth(par.P_ind) = sum((par.k_ads.*par.beta).*...
        tile_B(B.*gdl_fun(M_growth_rate)).*g_fun_phage(B,P),2);
else
    dMRP_mat_growth(par.P_ind) = sum((par.k_ads.*par.beta).*tile_B(B).*g_fun_phage(B,P),2);
end

%Compute consumption of resources
dMRP_mat_consumption(par.N_ind) = -(g_fun_microbe(N,par.K)./N)...
   .*transpose(sum(par.mu.*repmat(B,1,par.p),1));

%Compute consumption of microbes
if par.gdl %If growth-dependent lysis, scale by bacterial growth
    dMRP_mat_consumption(par.B_ind) = -gdl_fun(M_growth_rate).*transpose(sum(par.k_ads...
        .*tile_P(P).*g_fun_phage(B,P),1));
else
    dMRP_mat_consumption(par.B_ind) = -transpose(sum(par.k_ads...
        .*tile_P(P).*g_fun_phage(B,P),1));
end

%Get final dMRP_mat
dMRP_mat = dMRP_mat_dilution + dMRP_mat_influx + dMRP_mat_growth + dMRP_mat_consumption;

dMRP = dMRP_mat(:);

end