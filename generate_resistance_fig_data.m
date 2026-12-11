%GENERATE_RESISTANCE_FIG_DATA Simulate phage therapy of a monoculture with
%phage-resistant mutants.
%
%   Section 1: Example time courses with no resistance, de novo resistance
%              (resistant mutant starting at 1 per mL at phage addition),
%              and pre-existing resistance (1% of the bacteria).
%   Section 2: Crash fold change with vs. without resistance, across k_ads.
%   Section 3: Resistant dynamics across MOI.
%   Section 4: Sensitive dynamics across initial resistant fractions.
%
%   In every section the resistant mutant grows 1% more slowly than the
%   sensitive strain (f_mu = -0.01) and is not adsorbed by the phage
%   (f_k_ads = -1, so k_ads = 0).
%
%   Inputs:
%     parameters/default_hpar.mat  (hpar)
%     parameters/ecoli_par.mat     (mu, Y, K, d, kappa, beta, N_S, h_P, h_B,
%                                   t_sim)
%
%   Outputs (each section clears the workspace, then saves all of it):
%     figure_generation/data/resistance_example_fig_data.mat       (Figs. 3B, C)
%     figure_generation/data/resistance_sweep_data.mat             (Fig. 3F)
%     figure_generation/data/MOI_vs_resistance_emergence.mat       (Fig. 3D)
%     figure_generation/data/res_frac_vs_resistance_emergence.mat  (Fig. 3E)
%
%   Run this script from the repository root, from start to finish. The
%   random seed is set only in Section 1, and the later sections continue
%   from that random number stream. Only Section 2 depends on it: it starts
%   from the random initial condition drawn in generate_MRP_parameter_struct.

%% Section 1: example time courses with and without resistance (Figs. 3B, C)

clear; clc
rng(0, 'twister')  % Fixed seed for reproducible random initial conditions

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
MOI        = 2;
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation
[par, y0] = generate_MRP_parameter_struct(hpar);
par.S(2) = d*N_S;
y0(1) = 1;    % B
y0(2) = N_S;  % N

% Bisaturation kinetics (off)
par.bi_sat_lysis = 0;
par.h_P = h_P;
par.h_B = h_B;

par.mu = mu;
par.Y  = Y;
par.K  = K;
par.d(:) = d;
par.sat_growth = true;
[tout, yout] = run_MRP_ode_log(par, y0, t_assem, integrator);

% Add phage to the steady state (no resistance)
B0 = yout(end,1);
P0 = MOI*B0;
[par_inv, y0_inv] = add_phage(par, yout(end,:), hpar, target_ind, P0);
par_inv.beta  = beta;
par_inv.k_ads = kappa;
par_inv.d(3)  = d;
R0 = beta*par_inv.k_ads*B0/d;
[tout_inv, yout_inv] = run_MRP_ode_log(par_inv, y0_inv, t_sim, integrator);  % t_sim from ecoli_par.mat
first_fc = analyze_minima(yout_inv(:,1));

% Resistant mutant
to_mutate     = 1;               % Bacterium that gains resistance
f_mu_range    = [-0.01, -0.01];  % Fractional change in mu
f_k_ads_range = [-1, -1];        % Fractional change in k_ads
res_IC        = 1;               % Initial resistant density (mL^-1)

% De novo resistance
[par_res, y0_res] = generate_resistance(par_inv, y0_inv, to_mutate, f_mu_range, f_k_ads_range, res_IC);
[tout_res, yout_res] = run_MRP_ode_log(par_res, y0_res, t_sim, integrator);

% Pre-existing resistance, with the same total bacterial density
pre_frac = 0.01;  % Initial resistant fraction
y0_res_pre = y0_res;
y0_res_pre(par_res.mutant_ind) = y0_inv(1)*pre_frac;
y0_res_pre(1) = (1-pre_frac)*y0_inv(1);
[tout_res_pre, yout_res_pre] = run_MRP_ode_log(par_res, y0_res_pre, t_sim, integrator);

save('figure_generation/data/resistance_example_fig_data.mat')

%% Section 2: crash fold change with vs. without resistance, across k_ads (Fig. 3F)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

MOI        = 2;
target_ind = 1;  % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation. Unlike the other sections,
% this starts from the random initial condition y0.
[par, y0] = generate_MRP_parameter_struct(hpar);
par.S(2) = d*N_S;

% Bisaturation kinetics (off)
par.bi_sat_lysis = 0;
par.h_P = h_P;
par.h_B = h_B;

par.mu = mu;
par.Y  = Y;
par.K  = K;
par.d(:) = d;
par.sat_growth = true;

% The phage-free steady state is the same for every k_ads, so run it once
[tout, yout] = run_MRP_ode_log(par, y0, t_sim, integrator);  % t_sim from ecoli_par.mat

% k_ads values
n_var = 125;
sweep_kappa_vec = logspace(log10(1e-3*kappa), log10(5*kappa), n_var);

% Parameter table, filled with results below
sim_results = combinations(sweep_kappa_vec);
sim_results.Properties.VariableNames = {'kappa'};

% Resistant mutant (as in Section 1)
to_mutate     = 1;               % Bacterium that gains resistance
f_mu_range    = [-0.01, -0.01];  % Fractional change in mu
f_k_ads_range = [-1, -1];        % Fractional change in k_ads
res_IC        = 1;               % Initial resistant density (mL^-1)
pre_frac      = 0.01;            % Initial resistant fraction (pre-existing)

for i = 1:size(sim_results,1)

    % Add phage to the steady state
    sim_results.B0(i) = yout(end,1);
    P0 = MOI*sim_results.B0(i);
    [par_i_inv, y0_i_inv] = add_phage(par, yout(end,:), hpar, target_ind, P0);
    par_i_inv.beta  = beta;
    par_i_inv.k_ads = sim_results.kappa(i);
    par_i_inv.d(3)  = d;

    sim_results.R0(i) = beta*par_i_inv.k_ads*sim_results.B0(i)/d;

    % No resistance
    [tout_i_inv, yout_i_inv] = run_MRP_ode_log(par_i_inv, ...
        y0_i_inv, t_sim, integrator);
    sim_results.first_fc_numeric(i) = analyze_minima(yout_i_inv(:,1));

    % De novo resistance: crash fold change of sensitive and of total bacteria
    [par_i_res, y0_i_res] = generate_resistance(par_i_inv, y0_i_inv, ...
        to_mutate, f_mu_range, f_k_ads_range, res_IC);
    [tout_i_res, yout_i_res] = run_MRP_ode_log(par_i_res, y0_i_res, t_sim, integrator);
    sim_results.first_denovo_res(i) = analyze_minima(yout_i_res(:,1));
    sim_results.first_denovo_res_total(i) = analyze_minima(yout_i_res(:,1) + yout_i_res(:,2));

    % Pre-existing resistance, with the same total bacterial density
    y0_i_res_pre = y0_i_res;
    y0_i_res_pre(par_i_res.mutant_ind) = y0_i_inv(1)*pre_frac;
    y0_i_res_pre(1) = (1-pre_frac)*y0_i_inv(1);
    [tout_i_res_pre, yout_i_res_pre] = run_MRP_ode_log(par_i_res, y0_i_res_pre, t_sim, integrator);
    sim_results.first_pre_res(i) = analyze_minima(yout_i_res_pre(:,1));
    sim_results.first_pre_res_total(i) = analyze_minima(yout_i_res_pre(:,1) + yout_i_res_pre(:,2));

    disp(['Finished sweep simulation ', num2str(i)])

end

save('figure_generation/data/resistance_sweep_data.mat')

%% Section 3: resistant dynamics across MOI (Fig. 3D)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
t_inv      = 1000;   % Invasion time without resistance (h)
MOI        = 2;      % MOI without resistance
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation and half the nutrient supply
[par_sat1, y0_sat1] = generate_MRP_parameter_struct(hpar);
par_sat1.S(2) = d*N_S*0.5;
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

% Add phage to the steady state, with k_ads and phage decay both 10x lower
% (no resistance)
B0_sat1 = yout_sat1(end,1);
P0_sat1 = MOI*B0_sat1;
[par_sat1_inv, y0_sat1_inv] = add_phage(par_sat1, yout_sat1(end,:), hpar, target_ind, P0_sat1);
par_sat1_inv.beta  = beta;
par_sat1_inv.k_ads = kappa*0.1;
par_sat1_inv.d(3)  = d*0.1;
R0_sat1 = beta*par_sat1_inv.k_ads*B0_sat1/par_sat1_inv.d(3);
[tout_sat1_inv, yout_sat1_inv] = run_MRP_ode_log(par_sat1_inv, y0_sat1_inv, t_inv, integrator);
first_fc_sat1 = analyze_minima(yout_sat1_inv(:,1));

% Resistant mutant (as in Section 1), present at phage addition
to_mutate     = 1;               % Bacterium that gains resistance
f_mu_range    = [-0.01, -0.01];  % Fractional change in mu
f_k_ads_range = [-1, -1];        % Fractional change in k_ads
res_IC        = 1;               % Initial resistant density (mL^-1)
[par_res, y0_res] = generate_resistance(par_sat1_inv, y0_sat1_inv, to_mutate, f_mu_range, f_k_ads_range, res_IC);

% MOI values
n1      = 10;  % Number of MOI values (fig3.m loads n1)
MOI_vec = logspace(-2, 2, n1);

tout_res            = cell(1, n1);
yout_res            = cell(1, n1);
first_fc            = zeros(1, n1);
first_fc_time       = zeros(1, n1);
total_first_fc      = zeros(1, n1);
total_first_fc_time = zeros(1, n1);
t_res_expansion     = zeros(1, n1);
t_sens_crash        = zeros(1, n1);

for i = 1:n1

    y0_res(par_res.P_ind) = MOI_vec(i)*B0_sat1;
    [tout_res{i}, yout_res{i}] = run_MRP_ode_log(par_res, y0_res, t_sim, integrator);  % t_sim from ecoli_par.mat

    % First crash fold change and its time, for sensitive and for total bacteria
    [first_fc(i), ~, ~, first_fc_time(i)] = analyze_minima(yout_res{i}(:,1), tout_res{i});
    [total_first_fc(i), ~, ~, total_first_fc_time(i)] = ...
        analyze_minima(yout_res{i}(:,1) + yout_res{i}(:,2), tout_res{i});

    % Time when the resistant density first exceeds 10% of B0
    t_res_expansion(i) = tout_res{i}(find(yout_res{i}(:,2) > 0.1*B0_sat1, 1, 'first'));

    % Time when the sensitive density first drops below 1e-4 of B0 (NaN if never)
    sens_crash_ind = yout_res{i}(:,1) < 1e-4*B0_sat1;
    if any(sens_crash_ind)
        t_sens_crash(i) = tout_res{i}(find(sens_crash_ind, 1, 'first'));
    else
        t_sens_crash(i) = NaN;
    end

    disp(['Finished resistance simulation ', num2str(i)])

end

save('figure_generation/data/MOI_vs_resistance_emergence.mat')

%% Section 4: sensitive dynamics across initial resistant fractions (Fig. 3E)

clear; clc

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
MOI        = 2;
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free ecosystem with growth saturation (as in Section 1)
[par, y0] = generate_MRP_parameter_struct(hpar);
par.S(2) = d*N_S;
y0(1) = 1;    % B
y0(2) = N_S;  % N

% Bisaturation kinetics (off)
par.bi_sat_lysis = 0;
par.h_P = h_P;
par.h_B = h_B;

par.mu = mu;
par.Y  = Y;
par.K  = K;
par.d(:) = d;
par.sat_growth = true;
[tout, yout] = run_MRP_ode_log(par, y0, t_assem, integrator);

% Add phage to the steady state (no resistance)
B0 = yout(end,1);
P0 = MOI*B0;
[par_inv, y0_inv] = add_phage(par, yout(end,:), hpar, target_ind, P0);
par_inv.beta  = beta;
par_inv.k_ads = kappa;
par_inv.d(3)  = d;
R0 = beta*par_inv.k_ads*B0/d;
[tout_inv, yout_inv] = run_MRP_ode_log(par_inv, y0_inv, t_sim, integrator);  % t_sim from ecoli_par.mat
first_fc = analyze_minima(yout_inv(:,1));

% Resistant mutant (as in Section 1)
to_mutate     = 1;               % Bacterium that gains resistance
f_mu_range    = [-0.01, -0.01];  % Fractional change in mu
f_k_ads_range = [-1, -1];        % Fractional change in k_ads
res_IC        = 1;               % Initial resistant density (mL^-1)
[par_res, y0_res] = generate_resistance(par_inv, y0_inv, to_mutate, f_mu_range, f_k_ads_range, res_IC);

% Initial resistant fractions, with the same total bacterial density
n_frac       = 10;
pre_frac_vec = logspace(-7, -1, n_frac);

tout_res = cell(1, n_frac);
yout_res = cell(1, n_frac);

for i = 1:n_frac

    pre_frac = pre_frac_vec(i);
    y0_res_pre = y0_res;
    y0_res_pre(par_res.mutant_ind) = y0_inv(1)*pre_frac;
    y0_res_pre(1) = (1-pre_frac)*y0_inv(1);
    [tout_res{i}, yout_res{i}] = run_MRP_ode_log(par_res, y0_res_pre, t_sim, integrator);

end

save('figure_generation/data/res_frac_vs_resistance_emergence.mat')
