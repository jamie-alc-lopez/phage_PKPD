%GENERATE_COMMUNITY_FIG_DATA Simulate phage therapy of a target bacterium
%with and without a competitor.
%
%   Two bacteria share nutrient 2. The target (bacterium 1) also uses
%   nutrient 1, and the competitor (bacterium 2) also uses nutrient 3, its
%   private nutrient. The script sweeps the supply of nutrient 3, which sets
%   the size of the competitor, at four dilution rates. For each community,
%   phage that infect only the target are added at a fixed density, and the
%   result is compared with a monoculture of the target.
%
%   Inputs:
%     parameters/default_hpar.mat  (hpar)
%     parameters/ecoli_par.mat     (mu, Y, K, d, kappa, beta, N_S, h_P, h_B)
%
%   Output (saves the whole workspace):
%     figure_generation/data/variable_competitor_community_fig_data.mat  (Fig. 4)
%
%   Run this script from the repository root. Every parameter and initial
%   condition drawn at random in generate_MRP_parameter_struct and add_phage
%   is overwritten below.

%% Sweep across competitor nutrient supply and dilution rate (Fig. 4)

clear; clc
rng(0, 'twister')  % Fixed seed, for consistency with the other scripts

load('parameters/default_hpar.mat')
load('parameters/ecoli_par.mat')

t_assem    = 10000;  % Phage-free assembly time (h)
t_inv      = 1000;   % Phage invasion time (h)
P0         = 1e8;    % Phage density added (mL^-1)
target_ind = 1;      % Bacterium infected by the phage
integrator = 'ode15s';

% Phage-free community: 2 bacteria and 3 nutrients, with growth saturation
hpar.m = 2;
hpar.p = 3;
[par, y0] = generate_MRP_parameter_struct(hpar);
par.Y(:) = Y;
par.K(:) = K;
par.sat_growth = true;
y0(par.B_ind) = 1;
y0(par.N_ind) = N_S;

% Bisaturation kinetics (off)
par.bi_sat_lysis = 0;
par.h_P = h_P;
par.h_B = h_B;

% Nutrient use: each bacterium puts a fraction f_private of its uptake on
% its private nutrient (1 for the target, 3 for the competitor) and the
% rest on the shared nutrient 2
f_private = 0.2;
par.mu = mu*[f_private, 1-f_private, 0; 0, 1-f_private, f_private];

% Supply of the competitor's private nutrient (in units of d*N_S*d_mult)
n_supply   = 183;
supply_vec = logspace(-5, 1, n_supply);

% Dilution-rate multipliers (fig4.m plots d_mult(4) = 0.5)
n_d    = 4;
d_mult = logspace(-5, log10(0.5), n_d);

par_rc        = cell(n_supply, n_d);
tout_rc       = cell(n_supply, n_d);
yout_rc       = cell(n_supply, n_d);
par_inv       = cell(n_supply, n_d);
tout_inv      = cell(n_supply, n_d);
yout_inv      = cell(n_supply, n_d);
par_mono      = cell(n_supply, n_d);
tout_mono     = cell(n_supply, n_d);
yout_mono     = cell(n_supply, n_d);
par_mono_inv  = cell(n_supply, n_d);
tout_mono_inv = cell(n_supply, n_d);
yout_mono_inv = cell(n_supply, n_d);
B0_1           = zeros(n_supply, n_d);
B0_2           = zeros(n_supply, n_d);
R0_P           = zeros(n_supply, n_d);
first_fc       = zeros(n_supply, n_d);
lowest_fc      = zeros(n_supply, n_d);
n_min          = zeros(n_supply, n_d);
B0_mono_1      = zeros(n_supply, n_d);
R0_mono_P      = zeros(n_supply, n_d);
first_fc_mono  = zeros(n_supply, n_d);
lowest_fc_mono = zeros(n_supply, n_d);
n_min_mono     = zeros(n_supply, n_d);

for i = 1:n_supply
    for j = 1:n_d

        % Dilution rates, and supplies of nutrients 1, 2, and 3
        par.d(:) = d*d_mult(j);
        par.S(par.N_ind) = d*N_S*[0.05; 0.5; supply_vec(i)]*d_mult(j);
        par_rc{i,j} = par;

        % Phage-free community
        [tout_rc{i,j}, yout_rc{i,j}] = run_MRP_ode_log(par_rc{i,j}, y0, t_assem, integrator);
        B0_1(i,j) = yout_rc{i,j}(end,1);  % Target
        B0_2(i,j) = yout_rc{i,j}(end,2);  % Competitor

        % Add phage to the community steady state
        [par_inv{i,j}, y0_inv] = add_phage(par_rc{i,j}, yout_rc{i,j}(end,:), hpar, target_ind, P0);
        par_inv{i,j}.beta(1,1)  = beta;
        par_inv{i,j}.k_ads(1,1) = kappa*1.5;
        par_inv{i,j}.d(par_inv{i,j}.P_ind) = d;  % Phage decay is not scaled by d_mult

        R0_P(i,j) = beta*par_inv{i,j}.k_ads(1,1)*B0_1(i,j)/d;
        [tout_inv{i,j}, yout_inv{i,j}] = run_MRP_ode_log(par_inv{i,j}, y0_inv, t_inv, integrator);
        [first_fc(i,j), lowest_fc(i,j), n_min(i,j)] = analyze_minima(yout_inv{i,j}(:,1));

        % Monoculture of the target: the competitor starts below the trim
        % threshold, so trim_ecosystem removes it
        y0_mono = y0;
        y0_mono(2) = 1e-300;
        [y0_mono, par_mono{i,j}] = trim_ecosystem(y0_mono, par_rc{i,j}, 1e-1);
        [tout_mono{i,j}, yout_mono{i,j}] = run_MRP_ode_log(par_mono{i,j}, y0_mono, t_assem, integrator);
        B0_mono_1(i,j) = yout_mono{i,j}(end,1);

        % Add phage to the monoculture steady state, with the same phage parameters
        [par_mono_inv{i,j}, y0_mono_inv] = add_phage(par_mono{i,j}, yout_mono{i,j}(end,:), hpar, target_ind, P0);
        par_mono_inv{i,j}.beta(1,1)  = beta;
        par_mono_inv{i,j}.k_ads(1,1) = par_inv{i,j}.k_ads(1,1);
        par_mono_inv{i,j}.d(par_mono_inv{i,j}.P_ind) = d;  % Phage decay is not scaled by d_mult

        R0_mono_P(i,j) = beta*par_mono_inv{i,j}.k_ads(1,1)*B0_mono_1(i,j)/d;
        [tout_mono_inv{i,j}, yout_mono_inv{i,j}] = run_MRP_ode_log(par_mono_inv{i,j}, y0_mono_inv, t_inv, integrator);
        [first_fc_mono(i,j), lowest_fc_mono(i,j), n_min_mono(i,j)] = analyze_minima(yout_mono_inv{i,j}(:,1));

        disp(['Finished simulation ', num2str(i), ',', num2str(j)])

    end
end

save('figure_generation/data/variable_competitor_community_fig_data.mat')
