function [B_c,t,analytical_P,analytical_B,analytical_N] = compute_2phase_niche_overlap(yout,par,t_end)

%Extract parameters
B0 = yout(1,par.B_ind);
P0 = yout(1,par.P_ind);
N0 = yout(1,par.N_ind);
k_ads = par.k_ads;
mu = par.mu;
S = par.S(par.N_ind);
beta = par.beta;
d_N = par.d(par.N_ind);
d_B = par.d(par.B_ind);
d_P = par.d(par.P_ind);
Y = par.Y;

%Generate constants for later calculations
h11 = (P0+B0.*beta)./beta;
h12 = log(-B0*beta/P0)*(1/(P0 + B0*beta));
exp_term1 = @(t) exp(beta.*h11.*k_ads.*t);
exp_term2 = exp(beta.*h11.*h12);

%Get phase end times
%tphase1b = log((1-beta*k_ads*h11/d_P)*exp_term2)/(beta*k_ads*h11);
val1b = d_P/(beta*k_ads);
tphase1b = (1/(beta*k_ads*h11))*log(exp(beta*h11*h12)*(1-h11/val1b));

%Phase I functions
P_phase1 = @(t) beta.*h11.*exp_term1(t)./(exp_term1(t) - exp_term2);
B_phase1 = @(t) h11 - (h11.*exp_term1(t))./(exp_term1(t) - exp_term2);
N_phase1 = @(t) zeros(size(t)) + N0;

%Define phase I timerange and phase Ia endpoint
trange_phase1 = linspace(0,tphase1b,1000);

%Compute phase I trajectory
analytical_P1 = P_phase1(trange_phase1);
analytical_B1 = B_phase1(trange_phase1);
analytical_N1 = N_phase1(trange_phase1);

%Get initial conditions for phase II
B02 = analytical_B1(end);
P02 = analytical_P1(end);
N02 = analytical_N1(end);

%Define phase II timerange
trange_phase2 = linspace(tphase1b,t_end,1000);

%Generate constants for phase II calculations
h21 = P02;

%Phase II net bacterial growth rate, including bacterial dilution. With
%saturating growth, the nutrient rises far above K once the phage deplete
%the bacteria, so growth proceeds at its maximum rate. With linear growth,
%it is set by the fixed nutrient level.
if par.sat_growth
    r = sum(Y.*mu) - d_B;
else
    r = sum(Y.*mu.*N02) - d_B;
end

%Phase II functions
P_phase2 = @(t) h21.*exp(-d_P.*t);
B_phase2 = @(t) B02.*exp( r.*t - ...
    P02*k_ads/d_P + exp(-d_P.*t).*k_ads.*P02./d_P);
N_phase2 = @(t) zeros(size(t)) + N02;

%Compute phase II trajectory
analytical_P2 = P_phase2(trange_phase2-tphase1b);
analytical_B2 = B_phase2(trange_phase2-tphase1b);
analytical_N2 = N_phase2(trange_phase2 - tphase1b);

%Combine trajectories
t = [trange_phase1 trange_phase2];
analytical_P = real([analytical_P1 analytical_P2]);
analytical_B = real([analytical_B1 analytical_B2]);
analytical_N = real([analytical_N1 analytical_N2]);

%Compute minimum collapse B. If R0 <= 1 the phage cannot grow and there is
%no collapse. If r <= 0 the bacteria never regrow, so B decays to its
%plateau. If tc < 0 the bacteria are already regrowing at the start of
%phase II, so the minimum is the phase II initial condition.
R0 = B0*k_ads*beta/d_P;
if R0 <= 1
    B_c = B0;
elseif r <= 0
    B_c = real(B02*exp(-P02*k_ads/d_P));
else
    tc = max(real(-(1/d_P)*log(r/(P02*k_ads))),0);
    B_c = real(B_phase2(tc));
end


end