%GENERATE_MONOCULTURE_FIG_DATA Simulate phage invasion of bacterial monocultures.
%
%   Section 1: Example time courses for weak vs. strong growth saturation,
%              plus a logistic (steady-state nutrient) version of the model.
%   Section 2: Phage invasion across a range of reproductive ratios
%              R0^B / R0^P, set by scaling the dilution rate.
%   Section 3: Crash fold change across R0^P, set by scaling k_ads.
%   Section 4: Crash fold change across MOI.
%   Section 5: Sweep over feed nutrient concentration, with and without
%              growth saturation, compared with the analytical
%              approximations (compute_3phase_mono, compute_2phase_niche_overlap).
%
%   Inputs:
%     parameters/default_hpar.mat  (hpar)
%     parameters/ecoli_par.mat     (mu, Y, K, d, kappa, beta, N_S, h_P, h_B,
%                                   t_sim)
%
%   Outputs (each section clears the workspace, then saves all of it):
%     figure_generation/data/weak_strong_sat_fig_data.mat           (Figs. 1B-D, 2A)
%     figure_generation/data/variable_saturation_fig_data.mat       (Fig. 2C)
%     figure_generation/data/sat_variable_R0_monoculture_fig_data.mat  (Fig. 1C)
%     figure_generation/data/sat_variable_MOI_monoculture_fig_data.mat (Fig. 1D)
%     figure_generation/data/monoculture_sweep_comparison.mat       (Fig. 2B)
%
%   Run this script from the repository root, from start to finish. The
%   random seed is set only in Section 1, and the later sections continue
%   from that random number stream (initial conditions are drawn in
%   generate_MRP_parameter_struct).

%% Section 1: weak vs. strong growth saturation example (Figs. 1B-D, 2A)

clear; clc
rng(0, 'twister')  % Fixed seed for reproducible random initial conditions

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
t_inv      = 1000;   % Phage invasion time (h)
MOI        = 2;
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with weak growth saturation
[par_sat1, y0_sat1] = generate_MRP_parameter_struct(hpar);
par_sat1.S(2) = d*N_S;
y0_sat1(1) = 1;    % B
y0_sat1(2) = N_S;  % N

% Bisaturation kinetics (off)
par_sat1.bi_sat_lysis = 0;
par_sat1.h_P = h_P;
par_sat1.h_B = h_B;

par_sat1.mu = mu;
par_sat1.Y  = Y;
par_sat1.K  = K;
par_sat1.d(:) = d;
par_sat1.sat_growth = true;
[tout_sat1, yout_sat1] = run_MRP_ode_log(par_sat1, y0_sat1, t_assem, integrator);

% Add phage to the weak-saturation steady state
B0_sat1 = yout_sat1(end,1);
P0_sat1 = MOI*B0_sat1;
[par_sat1_inv, y0_sat1_inv] = add_phage(par_sat1, yout_sat1(end,:), hpar, target_ind, P0_sat1);
par_sat1_inv.beta  = beta;
par_sat1_inv.k_ads = kappa;
par_sat1_inv.d(3)  = d;
R0_sat1 = beta*par_sat1_inv.k_ads*B0_sat1/d;
[tout_sat1_inv, yout_sat1_inv] = run_MRP_ode_log(par_sat1_inv, y0_sat1_inv, t_inv, integrator);
first_fc_sat1 = analyze_minima(yout_sat1_inv(:,1));

% Phage-free ecosystem with strong growth saturation (dilution and supply x2.2)
par_sat2 = par_sat1;
par_sat2.d(:) = par_sat2.d(1)*2.2;
par_sat2.S(2) = par_sat2.S(2)*2.2;
[tout_sat2, yout_sat2] = run_MRP_ode_log(par_sat2, y0_sat1, t_assem, integrator);

% Add phage to the strong-saturation steady state
B0_sat2 = yout_sat2(end,1);
P0_sat2 = MOI*B0_sat2;
[par_sat2_inv, y0_sat2_inv] = add_phage(par_sat2, yout_sat2(end,:), hpar, target_ind, P0_sat2);
par_sat2_inv.beta  = beta;
par_sat2_inv.k_ads = kappa;
par_sat2_inv.d(3)  = d;
R0_sat2 = beta*par_sat2_inv.k_ads*B0_sat2/d;
[tout_sat2_inv, yout_sat2_inv] = run_MRP_ode_log(par_sat2_inv, y0_sat2_inv, t_inv, integrator);
first_fc_sat2 = analyze_minima(yout_sat2_inv(:,1));

% Logistic version of the strong-saturation model, with nutrient at steady state
par_logi = par_sat2_inv;
par_logi.M   = B0_sat1;  % Carrying capacity matches the weak-saturation steady state
par_logi.d_P = par_sat2_inv.d(par_sat2_inv.P_ind);
par_logi.fun = 'sts_sat';
y0_logi = [par_logi.M, MOI*par_logi.M];
[tout_logi, yout_logi] = run_logistic_ode(par_logi, y0_logi, t_sim);  % t_sim from ecoli_par.mat
first_fc_logi = analyze_minima(yout_logi(:,1));

% Uncomment to inspect the simulations
% plot_MRP(tout_sat1, yout_sat1, par_sat1, [0,24], 'log')
% plot_MRP(tout_sat1_inv, yout_sat1_inv, par_sat1_inv, [0,24], 'log')
% plot_MRP(tout_sat2, yout_sat2, par_sat2, [0,24], 'log')
% plot_MRP(tout_sat2_inv, yout_sat2_inv, par_sat2_inv, [0,24], 'log')

save('figure_generation/data/weak_strong_sat_fig_data.mat')

%% Section 2: sweep across reproductive ratios R0^B / R0^P (Fig. 2C)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
t_inv      = 1000;   % Phage invasion time (h)
MOI        = 2;
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation
[par_sat, y0_sat] = generate_MRP_parameter_struct(hpar);
par_sat.S(2) = d*N_S;
par_sat.sat_growth = true;
par_sat.Y  = Y;
par_sat.K  = K;
par_sat.mu = mu;
par_sat.d(:) = d;

% Dilution-rate multipliers
n_mult   = 10;
mult_vec = logspace(log10(0.01*23.11/20*2.062), log10(2.5*0.00982/0.01), n_mult);

eff_S    = zeros(1, n_mult);
B0       = zeros(1, n_mult);
R0_P     = zeros(1, n_mult);
R0_B     = zeros(1, n_mult);
first_fc = zeros(1, n_mult);
pred_fc1 = zeros(1, n_mult);
pred_fc2 = zeros(1, n_mult);
tout_inv = cell(1, n_mult);
yout_inv = cell(1, n_mult);

for i = 1:n_mult

    mult = mult_vec(i);

    % Scale all dilution rates, and correct the supply rate to compensate
    par_i = par_sat;
    par_i.d(:) = par_i.d(:)*mult;
    eff_S(i) = mult*par_i.S(2) + mult*(mult-1)*d^3*K/((Y*mu-mult*d)*(Y*mu-d));
    par_i.S(2) = eff_S(i);

    [tout_i, yout_i] = run_MRP_ode_log(par_i, y0_sat, t_assem, integrator);

    % Add phage to the steady state
    B0(i) = yout_i(end,1);
    P0 = MOI*B0(i);
    [par_i_inv, y0_i_inv] = add_phage(par_i, yout_i(end,:), hpar, target_ind, P0);
    par_i_inv.beta  = beta;
    par_i_inv.k_ads = kappa;
    par_i_inv.d(3)  = d;

    % R0^B is evaluated at the abiotic nutrient steady state, N_0 = S/d_N
    R0_P(i) = beta*par_i_inv.k_ads*B0(i)/d;
    N0_abiotic = par_i.S(par_i.N_ind)/par_i.d(par_i.N_ind);
    R0_B(i) = par_i.Y*par_i.mu*N0_abiotic/(par_i.K + N0_abiotic)*(1/par_i.d(1));

    [tout_inv{i}, yout_inv{i}] = run_MRP_ode_log(par_i_inv, y0_i_inv, t_inv, integrator);
    first_fc(i) = analyze_minima(yout_inv{i}(:,1));

    % Predicted crash fold changes
    pred_fc1(i) = exp((R0_B(i)-1)*(d*mult/d)*...
        log(R0_P(i)*(d/(d*mult)))*(1/(R0_B(i) - 1)) - R0_P(i));
    pred_fc2(i) = exp((R0_P(i)^2)*(d/(d*mult))*(K*d/par_i.S(2))*...
        1/(R0_B(i)*(1 + K/N0_abiotic)-1));

end

R0_ratio = R0_B./R0_P;

save('figure_generation/data/variable_saturation_fig_data.mat')

%% Section 3: sweep across R0^P by scaling k_ads (Fig. 1C)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_sim      = 240;  % Assembly and invasion time (h)
target_ind = 1;    % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation
[par_sat, y0_sat1] = generate_MRP_parameter_struct(hpar);
par_sat.S(2) = d*N_S;

% Bisaturation kinetics (off)
par_sat.bi_sat_lysis = 0;
par_sat.h_P = h_P;
par_sat.h_B = h_B;

par_sat.mu = mu;
par_sat.Y  = Y;
par_sat.K  = K;
par_sat.d(:) = d;
par_sat.sat_growth = true;

% k_ads multipliers
n_R0 = 50;
k_ads_mult_vec = logspace(0, log10(400), n_R0)/N_S;

% Dilution-rate (d_B, d_N) and supply multipliers: weak (1) and strong (2.2) saturation
d_mult_vec = [1; 2.2];

MOI_vec = 2;

R0       = zeros(n_R0, length(MOI_vec), length(d_mult_vec));
first_fc = zeros(n_R0, length(MOI_vec), length(d_mult_vec));

for i = 1:n_R0
    for j = 1:length(MOI_vec)
        for k = 1:length(d_mult_vec)

            par_ijk = par_sat;
            par_ijk.S(2) = d*N_S*d_mult_vec(k);
            par_ijk.d(:) = d*d_mult_vec(k);

            % Phage-free ecosystem
            [tout_ijk, yout_ijk] = run_MRP_ode_log(par_ijk, y0_sat1, t_sim, integrator);

            % Add phage to the steady state
            B0_ijk = yout_ijk(end,1);
            P0_ijk = MOI_vec(j)*B0_ijk;
            [par_ijk_inv, y0_ijk_inv] = add_phage(par_ijk, yout_ijk(end,:), hpar, target_ind, P0_ijk);
            par_ijk_inv.beta  = beta;
            par_ijk_inv.k_ads = kappa*k_ads_mult_vec(i);
            par_ijk_inv.d(3)  = d;

            R0(i,j,k) = beta*par_ijk_inv.k_ads*B0_ijk/d;

            % Phage invasion
            [tout_ijk_inv, yout_ijk_inv] = run_MRP_ode_log(par_ijk_inv, ...
                y0_ijk_inv, t_sim, integrator);
            first_fc(i,j,k) = analyze_minima(yout_ijk_inv(:,1));

            disp(['Finished variable R0 simulation ', num2str(i), ',', num2str(j), ',', num2str(k)])

        end
    end
end

save('figure_generation/data/sat_variable_R0_monoculture_fig_data.mat')

%% Section 4: sweep across MOI (Fig. 1D)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_sim      = 1000;  % Assembly and invasion time (h)
target_ind = 1;     % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation
[par_sat, y0_sat1] = generate_MRP_parameter_struct(hpar);
par_sat.S(2) = d*N_S;

% Bisaturation kinetics (off)
par_sat.bi_sat_lysis = 0;
par_sat.h_P = h_P;
par_sat.h_B = h_B;

par_sat.mu = mu;
par_sat.Y  = Y;
par_sat.K  = K;
par_sat.d(:) = d;
par_sat.sat_growth = true;

n_MOI   = 100;
MOI_vec = logspace(-3, 2, n_MOI);

% Dilution-rate (d_B, d_N) and supply multipliers: weak (1) and strong (2.2) saturation
d_mult_vec = [1; 2.2];

% Feed nutrient concentrations (rows: sets, columns: dilution-rate multipliers)
N_S_mat = [100 100];

first_fc = zeros(n_MOI, size(N_S_mat,1), length(d_mult_vec));

for i = 1:n_MOI
    for j = 1:size(N_S_mat,1)
        for k = 1:length(d_mult_vec)

            par_ijk = par_sat;
            par_ijk.S(2) = d*N_S_mat(j,k)*d_mult_vec(k);
            par_ijk.d(:) = d*d_mult_vec(k);

            % Phage-free ecosystem
            [tout_ijk, yout_ijk] = run_MRP_ode_log(par_ijk, y0_sat1, t_sim, integrator);

            % Add phage to the steady state
            P0_ijk = MOI_vec(i)*yout_ijk(end,1);
            [par_ijk_inv, y0_ijk_inv] = add_phage(par_ijk, yout_ijk(end,:), hpar, target_ind, P0_ijk);
            par_ijk_inv.beta  = beta;
            par_ijk_inv.k_ads = kappa;
            par_ijk_inv.d(3)  = d;

            % Phage invasion
            [tout_ijk_inv, yout_ijk_inv] = run_MRP_ode_log(par_ijk_inv, ...
                y0_ijk_inv, t_sim, integrator);
            first_fc(i,j,k) = analyze_minima(yout_ijk_inv(:,1));

            disp(['Finished variable MOI simulation ', num2str(i), ',', num2str(j), ',', num2str(k)])

        end
    end
end

save('figure_generation/data/sat_variable_MOI_monoculture_fig_data.mat')

%% Section 5: sweep for comparison with the analytical approximation (Fig. 2B)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
t_inv      = 1000;   % Phage invasion time (h)
t_end      = 200;    % End time for the analytical approximations (h)
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem; growth saturation and mu are set per simulation
[par_base, y0_base] = generate_MRP_parameter_struct(hpar);
par_base.Y = Y;
par_base.K = 1e-5;  % Small K, so saturating growth is strongly saturated
par_base.d(1) = d*2.2;
par_base.d(2) = 0;

n_var = 20;  % Number of values for each swept variable

% Swept MOI, feed nutrient concentration, k_ads, and growth saturation
sweep_MOI_vec   = 100;
sweep_N_S_vec   = logspace(0, log10(400), n_var);
sweep_kappa_vec = logspace(log10(kappa), log10(kappa), 1);
sweep_sat_vec   = [false; true];

% Parameter table, filled with results below
sim_results = combinations(sweep_MOI_vec, sweep_N_S_vec, sweep_kappa_vec, ...
    sweep_sat_vec);
sim_results.Properties.VariableNames = {'MOI','N_S','kappa','sat'};

% Linear growth uses mu/K, the low-nutrient slope of Monod growth with the
% E. coli K (not the smaller K above)
sim_results.mu(sim_results.sat == 0) = mu/K;
sim_results.mu(sim_results.sat == 1) = mu;

% Larger k_ads with saturation so both sets fit on the same axes. Each set
% is compared with its own analytical result, so they need not share a model.
sim_results.kappa(sim_results.sat == 1) = 5*sim_results.kappa(sim_results.sat == 1);

for i = 1:size(sim_results,1)

    par_i = par_base;
    par_i.mu = sim_results.mu(i);
    par_i.sat_growth = sim_results.sat(i);
    par_i.S(2) = d*sim_results.N_S(i);

    % Phage-free ecosystem
    [tout_i, yout_i] = run_MRP_ode_log(par_i, y0_base, t_assem, integrator);

    % Add phage to the steady state
    sim_results.B0(i) = yout_i(end,1);
    P0_i = sim_results.MOI(i)*sim_results.B0(i);
    [par_i_inv, y0_i_inv] = add_phage(par_i, yout_i(end,:), hpar, target_ind, P0_i);
    par_i_inv.beta  = beta;
    par_i_inv.k_ads = sim_results.kappa(i);
    par_i_inv.d(3)  = d;

    sim_results.R0(i) = beta*par_i_inv.k_ads*sim_results.B0(i)/d;

    % Phage invasion
    [tout_i_inv, yout_i_inv] = run_MRP_ode_log(par_i_inv, ...
        y0_i_inv, t_inv, integrator);
    sim_results.first_fc_numeric(i) = analyze_minima(yout_i_inv(:,1));

    % Analytical approximations
    [B_c_3mono, ~, ~, ~, ~, ~, sim_results.first_fc_mono_num(i), ...
        sim_results.t_collapse(i)] = compute_3phase_mono(yout_i_inv, par_i_inv, t_end);
    sim_results.first_fc_mono(i) = B_c_3mono/yout_i_inv(1,1);

    B_c_2niche = compute_2phase_niche_overlap(yout_i_inv, par_i_inv, t_end);
    sim_results.first_fc_niche(i) = B_c_2niche/yout_i_inv(1,1);

    disp(['Finished sweep simulation ', num2str(i)])

end

save('figure_generation/data/monoculture_sweep_comparison.mat')
