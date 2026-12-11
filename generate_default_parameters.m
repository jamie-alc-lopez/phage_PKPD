%% This section generates a default hyperparameter structure where most
%parameters are set to unity. 

%Rerunning it is not needed for figure regeneration. 

clear;clc

hpar.sat_growth = 0;
hpar.K_range = [1 1];
hpar.m = 1;
hpar.p = 1;
hpar.q = 0;
hpar.m_eff = 1;
hpar.p_eff= 1;
hpar.phage_present = 0;
hpar.gdl = 0;
hpar.saturating_gdl = 0; 
hpar.microbe_budget_range = [1 1];
hpar.phage_budget_range = [1 1];
hpar.microbe_yield_range = [1 1];
hpar.phage_yield_range = 1*[1 1];
hpar.d_range = [0.01 0.01];
hpar.S_dist = 'lognormal';
hpar.S_mean = 0.75;
hpar.S_logstd = 3;
hpar.bi_sat_lysis = false;

hpar.ex_nihilo_range = [0,0];

save('parameters/default_hpar.mat')


%% This section generates a parameter set based on data from E. coli

clear;clc

%This simulation is meant to approximate the growth dynamics of E. coli
%biomass is originally from OD, so it is wet biomass 

K = 0.073; %Monod K, from Lendenmann 1998, mg/L (glucose)
mu = 1.96; %Max uptake, (mg sugar)(mg biomass)–1h–1 (glucose)
mu = mu*2.2554; %this makes the max growth rate 22.4 minutes, matching UPEC mean from Forsyth 2018
Y = 0.42; % Yield, (mg biomass)(mg sugar)–1 (glucose)
beta = 100; %burst size 100
d = 0.3; % Dilution,  h^-1, Lendenmann 1996
kappa = 1e-10*60*0.09/d; %Infectivity, mL/(phage h), from range of Blazanin 2023
N_S = 100; %mg/L %Feed concentration of glucose
biomass_conv = 1e6; %Biomass conversation factor, 1e6 (CFUs/mL)/(mg/L) biomass (using E. coli wet mass of 1 pg)
mu = mu./biomass_conv; %Goes to (mg sugar/L) (CFUs/mL)^-1 h^-1
Y = Y.*biomass_conv; %Goes to (CFUs/mL)/(mg sugar/L)
MOI = 10; %Default multiplicity of infection
t_sim = 10000; %Default simulation time in hours
h_P = 1.5e7;
h_B = 3.56e7;
save('parameters/ecoli_par.mat')

