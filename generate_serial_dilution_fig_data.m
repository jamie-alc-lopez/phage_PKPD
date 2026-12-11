%GENERATE_SERIAL_DILUTION_FIG_DATA Simulate phage therapy in a serial
%dilution batch.
%
%   Section 1: Target monoculture, with and without phage, across phage
%              reproductive ratios (set by scaling k_ads).
%   Section 2: Target with a competitor, across initial competitor
%              densities.
%
%   Each simulation is a single 48 h batch with no dilution, decay, or
%   nutrient supply within the batch, growth saturation, and saturating
%   growth-dependent lysis. The target starts at 1e7 per mL, with phage at
%   MOI 10.
%
%   Naming: "mono" and "Ef" refer to the target and "kleb" to the
%   competitor. These names are kept because fig5.m and
%   fig5_serial_dilution_schematic.m load them, along with mu and Y.
%
%   Inputs:
%     parameters/default_hpar.mat  (hpar)
%     parameters/ecoli_par.mat     (mu, Y, beta, kappa)
%
%   Outputs (each section clears the workspace, then saves all of it):
%     figure_generation/data/serial_dilution_variable_R0.mat          (Figs. 5B, C;
%         batch sketches in fig5_serial_dilution_schematic.m)
%     figure_generation/data/serial_dilution_variable_competitor.mat  (Figs. 5D, E)
%
%   Run this script from the repository root. Each section sets rng(666)
%   before generate_MRP_parameter_struct, but every parameter drawn at
%   random there and in add_phage and generate_resistance is either
%   overwritten or drawn from a zero-width range.

%% Section 1: target monoculture across phage reproductive ratios (Figs. 5B, C)

clear; clc

% Batch properties
DF         = 1/200;  % Dilution factor between batches
t_batch    = 48;     % Batch length (h)
n_batches  = 1;
integrator = 'ode15s';

% Target monoculture: 1 bacterium and 1 nutrient, no dilution within the
% batch, growth saturation, and saturating growth-dependent lysis
load('parameters/default_hpar.mat')
hpar.sat_growth = 1;
hpar.m = 1;
hpar.p = 1;
hpar.d_range = [0,0];
hpar.q = 0;
hpar.gdl = 1;
hpar.saturating_gdl = 1;

load('parameters/ecoli_par.mat')
rng(666)
par_mono = generate_MRP_parameter_struct(hpar);
par_mono.S(:) = 0;  % No supply within the batch
par_mono.mu = mu;
par_mono.Y  = Y;
par_mono.K  = 700;  % mg/L

% Add phage that infect the target. The initial conditions passed to
% add_phage are placeholders; its initial-condition output is not used.
y0 = [1, 1];
target_ind = 1;
P0 = 1e7;
par_mono_inv = add_phage(par_mono, y0, hpar, target_ind, P0);
par_mono_inv.beta(1)  = beta;
par_mono_inv.k_ads(1) = kappa;
par_mono_inv.d(3)     = 0;  % No phage decay

% Initial conditions
init_Ef = 1e7;  % Target density (mL^-1)
MOI     = 10;
N0      = 2e3;  % Nutrient concentration at the start of each batch (mg/L)
plt     = 0;    % No plots from run_serial_dilution

% Phage-free reference
y0_mono = [init_Ef; N0];
[y0_mat_mono, tout_cell_mono, yout_cell_mono] = ...
    run_serial_dilution(par_mono, N0, DF, y0_mono, n_batches, t_batch, integrator, plt);
mono_fc = analyze_minima(yout_cell_mono{1}(:,1));

% k_ads multipliers
n_kappa    = 300;
kappa_mult = logspace(-2.2, 1, n_kappa);

tout_cell_mono_inv = cell(1, n_kappa);
yout_cell_mono_inv = cell(1, n_kappa);
serialdil_fc       = zeros(1, n_kappa);
R0P                = zeros(1, n_kappa);
R0_ratio           = zeros(1, n_kappa);

y0_mono_inv = [init_Ef; N0; init_Ef*MOI];

for i = 1:n_kappa

    par_mono_inv.k_ads = kappa*kappa_mult(i);
    [y0_mat_mono_inv, tout_cell_mono_inv{i}, yout_cell_mono_inv{i}] = ...
        run_serial_dilution(par_mono_inv, N0, DF, y0_mono_inv, n_batches, t_batch, integrator, plt);

    % Crash fold change: lowest target density in the batch, relative to the start
    serialdil_fc(i) = min(yout_cell_mono_inv{i}{1}(:,1))/yout_cell_mono_inv{i}{1}(1,1);

    % R0^P, with -log(DF)/t_batch as the effective dilution rate, and
    % R0^P/R0^B, the initial phage growth rate over the initial target
    % growth rate
    R0P(i)      = beta*par_mono_inv.k_ads*init_Ef/(-log(DF)/t_batch);
    R0_ratio(i) = beta*par_mono_inv.k_ads*init_Ef./(Y*mu*(N0/(N0 + par_mono.K)));

end

save('figure_generation/data/serial_dilution_variable_R0.mat')

%% Section 2: target with a competitor, across initial competitor densities (Figs. 5D, E)

clear; clc

load('parameters/ecoli_par.mat')

% Nutrient 1 is private to the target, 2 is shared, and 3 is private to
% the competitor. mu holds the target's uptake rates (fig5.m uses mu(1)).
mu    = [mu(1), mu(1), 0];
kappa = 0.25*kappa;

% Batch properties
DF         = 1/200;  % Dilution factor between batches
N0_1       = 2e1;    % Target's private nutrient (mg/L)
N0_2       = 4e2;    % Shared nutrient (mg/L)
N0_3       = 0.6e2;  % Competitor's private nutrient (mg/L)
N0         = [N0_1; N0_2; N0_3];  % Nutrient concentrations at the start of each batch
t_batch    = 48;     % Batch length (h)
n_batches  = 1;
integrator = 'ode15s';

init_Ef = 1e7;  % Target density (mL^-1)
MOI     = 10;
plt     = 0;    % No plots from run_serial_dilution

% Target alone: 1 bacterium and 3 nutrients, otherwise as in Section 1
load('parameters/default_hpar.mat')
hpar.sat_growth = 1;
hpar.m = 1;
hpar.p = 3;
hpar.d_range = [0,0];
hpar.q = 0;
hpar.gdl = 1;
hpar.saturating_gdl = 1;
comp_mult = 1.05;  % Competitor uptake rates relative to the target's

rng(666)
par_mono = generate_MRP_parameter_struct(hpar);
par_mono.S(:) = 0;  % No supply within the batch
par_mono.mu = mu;
par_mono.Y  = Y;
par_mono.K  = 400;  % mg/L

% Placeholder initial conditions for add_phage and generate_resistance,
% whose initial-condition outputs are not used
y0 = [1, 1];

% Settings for generate_resistance (see below)
f_mu_range    = [-0.03, -0.03];
f_k_ads_range = [-1, -1];
to_mutate     = 1;
res_IC        = 1e0;

% Target alone, with phage
target_ind = 1;
P0 = 1;  % Placeholder, as above
par_mono_inv = add_phage(par_mono, y0, hpar, target_ind, P0);
par_mono_inv.beta(1)  = beta;
par_mono_inv.k_ads(1) = kappa;
par_mono_inv.d(3)     = 0;  % No phage decay

y0_mono_inv = [init_Ef; N0; init_Ef*MOI];
[y0_mat_mono_inv, tout_cell_mono_inv, yout_cell_mono_inv] = ...
    run_serial_dilution(par_mono_inv, N0, DF, y0_mono_inv, n_batches, t_batch, integrator, plt);
mono_inv_fc = min(yout_cell_mono_inv{1}(:,1))./yout_cell_mono_inv{1}(1,1);

% Target with competitor. generate_resistance copies the target as a second
% bacterium, which is then given its own uptake rates and labeled as a
% separate species. The mutation settings have no effect on it: mu is
% overwritten, and there are no phage yet whose k_ads could change.
par_kleb = generate_resistance(par_mono, y0, to_mutate, f_mu_range, f_k_ads_range, res_IC);
par_kleb.mu(2,:) = [0 mu(2) mu(1)]*comp_mult;
par_kleb.mutant_ind(2) = 0;
par_kleb.microbe_id(2) = 2;

% Add phage that infect only the target
par_kleb_inv = add_phage(par_kleb, y0, hpar, target_ind, P0);
par_kleb_inv.beta(1)  = beta;
par_kleb_inv.k_ads(1) = par_mono_inv.k_ads(1);
par_kleb_inv.d(par_kleb_inv.P_ind) = 0;  % No phage decay

% Initial competitor densities
n_kleb    = 300;
comp_size = logspace(3, 10, n_kleb);  % mL^-1

tout_cell_kleb_inv = cell(1, n_kleb);
yout_cell_kleb_inv = cell(1, n_kleb);
serialdil_fc       = zeros(1, n_kleb);

for i = 1:n_kleb

    y0_kleb_inv = [init_Ef; comp_size(i); N0; init_Ef*MOI];
    [y0_mat_kleb_inv, tout_cell_kleb_inv{i}, yout_cell_kleb_inv{i}] = ...
        run_serial_dilution(par_kleb_inv, N0, DF, y0_kleb_inv, n_batches, t_batch, integrator, plt);

    % Crash fold change: lowest target density in the batch, relative to the start
    serialdil_fc(i) = min(yout_cell_kleb_inv{i}{1}(:,1))./yout_cell_kleb_inv{i}{1}(1,1);

end

save('figure_generation/data/serial_dilution_variable_competitor.mat')
