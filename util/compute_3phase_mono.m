function [B_collapse,t,analytical_P,analytical_B,analytical_N,R0,numerical_fc,t_collapse] = compute_3phase_mono(yout,par,t_end)


%Extract parameters
%This currently works in single resource or multi-resource monocultures
B0 = yout(1,par.B_ind);
P0 = yout(1,par.P_ind);
N0 = sum(yout(1,par.N_ind));
k_ads = par.k_ads;
S = max(par.S(par.N_ind));
mu = par.mu(par.S(par.N_ind)==S);
Y = par.Y(par.S(par.N_ind)==S);
beta = par.beta;
d_P = par.d(par.P_ind);
d_B = par.d(par.B_ind);

%Generate R0
R0 = B0*k_ads*beta/d_P;

%Generate constants for later calculations
h11 = (P0+B0.*beta)./beta;
h12 = log(-B0*beta/P0)*(1/(P0 + B0*beta));
%h12 = (1/(beta*h11))*log(1 - h11*beta/P0); %soln in terms of h11
exp_term1 = @(t) exp(beta.*h11.*k_ads.*t);
exp_term2 = exp(beta.*h11.*h12);

%Get phase end times
val1a = S/(2*mu*N0);
val1b = d_P/(beta*k_ads);
tphase1a = (1/(beta*k_ads*h11))*log(exp(beta*h11*h12)*(1-h11/val1a)); %Raw equation
tphase1b = (1/(beta*k_ads*h11))*log(exp(beta*h11*h12)*(1-h11/val1b));


%Phase I functions
P_phase1 = @(t) beta.*h11.*exp_term1(t)./(exp_term1(t) - exp_term2);
B_phase1 = @(t) h11 - h11.*exp_term1(t)./(exp_term1(t) - exp_term2);
N_phase1a = @(t) N0;
N_phase1b = @(t) N0 + S*(t-tphase1a);

%Define phase I timerange and phase Ia endpoint
trange_phase1 = linspace(0,tphase1b,1000);
phase1a_ind = trange_phase1 <= tphase1a;

%Compute phase I trajectory
analytical_P1 = P_phase1(trange_phase1);
analytical_B1 = B_phase1(trange_phase1);
analytical_N1 = nan(size(trange_phase1));
analytical_N1(phase1a_ind) = N_phase1a(trange_phase1(phase1a_ind));
analytical_N1(~phase1a_ind) = N_phase1b(trange_phase1(~phase1a_ind));

%Get initial conditions for phase II
B02 = analytical_B1(end);
P02 = analytical_P1(end);
N02 = analytical_N1(end);

%Define phase II timerange
trange_phase2 = linspace(tphase1b,t_end,1000);

%Generate constants for phase II calculations
h21 = P02;
h22 = B02/exp(k_ads*P02/d_P);

%Phase II functions (linear growth, including bacterial dilution)
P_phase2 = @(t) h21.*exp(-d_P.*t);
B_phase2 = @(t) h22.*exp( (mu.*N02.*Y - d_B).*t + ...
    0.5.*mu.*S.*Y.*t.^2 + exp(-d_P.*t).*k_ads.*P02./d_P);
N_phase2 = @(t) N02 + S*t;

%Compute phase II trajectory
analytical_P2 = P_phase2(trange_phase2-tphase1b);
analytical_B2 = B_phase2(trange_phase2-tphase1b);
analytical_N2 = N_phase2(trange_phase2 - tphase1b);

%Combine trajectories
t = [trange_phase1 trange_phase2];
analytical_P = real([analytical_P1 analytical_P2]);
analytical_B = real([analytical_B1 analytical_B2]);
analytical_N = real([analytical_N1 analytical_N2]);

%Compute minimum collapse B. Bacterial dilution enters as an effective
%shift of the phase II nutrient level. If t_collapse < 0 the bacteria are
%already regrowing at the start of phase II, so the minimum is the phase II
%initial condition. If R0 <= 1 the phage cannot grow and there is no
%collapse.
N02_eff = N02 - d_B/(mu*Y);
w_arg = d_P*P02*k_ads/(mu*S*Y)*exp(N02_eff*d_P/S);
t_collapse = max(real((1/d_P)*lambertw(w_arg) - N02_eff/S),0);
if R0 <= 1
    B_collapse = B0;
else
    B_collapse = real(B_phase2(t_collapse));
end

%Compute the numerical min B 
numerical_fc = analyze_minima(analytical_B);

% %Compute minimum collapse P numerically if collapse B computed
% %successfully
% if ~isnan(B_phase2(t_collapse)) && ~isnan(B_phase2(0))
% 
%     %Find the initial guess point
%     dPdt = beta*k_ads*analytical_B2 - d_P;
%     zero_indices = find(diff(sign(real(dPdt))));
%     selected_index = min([2,length(zero_indices)]);
%     if selected_index ~= 0
%         init_time = trange_phase2(selected_index) - tphase1b;
%     else
%         init_time = 0.1*tphase1b;
%     end
% 
%     %Solve numerically for exact point
%     solfun = @(t) (beta*k_ads*B_phase2(t) - d_P).^2;
%     t_collapse_P = fsolve(solfun,init_time);
%     P_collapse = P_phase2(t_collapse_P);
% 
% else
%     P_collapse = nan;
% end


end