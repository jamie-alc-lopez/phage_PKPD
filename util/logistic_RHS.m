function dy = logistic_RHS(t,y,par)

%This function is in logarithmic space

log_B = y(1);
log_P = y(2);

B = exp(log_B);
P = exp(log_P);

dy = zeros(size(y)); 

if strcmp(par.fun,'logi')
    dy(1) = par.Y*par.mu*(1 - B/par.M) - par.k_ads*P;
elseif strcmp(par.fun,'sts_linear')
    dy(1) = par.Y*par.S(par.N_ind)/(B) - par.k_ads*P -par.d(1);
elseif strcmp(par.fun,'sts_sat')
    N_star = par.S(par.N_ind)*par.K/(par.mu*B - par.S(par.N_ind));
    dy(1) = par.Y*par.mu*(N_star/(N_star + par.K)) - par.k_ads*P -par.d(1);
end


dy(2) = par.beta*par.k_ads*B - par.d_P; 



end