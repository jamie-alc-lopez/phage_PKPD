function [y0_mat,tout_cell,yout_cell,total_mass_cell] = ...
    run_serial_dilution(par,N0,DF,y0,n_batches,t_batch,integrator,plt)

%This runs a simple serial dilution with the MRP model

%Set up initial conditions
y0_mat = zeros(par.t,n_batches+1);
y0_mat(:,1) = y0;
%y0_mat(1,1) = DF*N0/(1-DF); %Steady-state of non-phage system
%y0_mat(2,1) = N0; %bolus
%y0_mat(3,1) = inv_pop; %Invading phage

total_mass_cell = {};

%Loop through batches
for i = 1:n_batches

    %Simulate a batch
    [tout_cell{i},yout_cell{i}] = run_MRP_ode_log(par,y0_mat(:,i),t_batch,integrator);

    %Perform the dilution
    y0_mat(par.B_ind,i+1) = yout_cell{i}(end,par.B_ind)*DF; %Dilute bacteria
    y0_mat(par.N_ind,i+1) = N0; %Replenish nutrients
    y0_mat(par.P_ind,i+1) = yout_cell{i}(end,par.P_ind)*DF; %Dilute phage

    %If only one phage, microbe, and resource, compute total mass
    if par.q == 1 && par.m == 1 && par.p == 1
        total_mass_cell{i} = sum(yout_cell{i}.*[1/par.Y, 1, 1/(par.beta.*par.Y)],2);
    end

    %Plot and save if specified
    if plt
        plot_MRP(tout_cell{i},yout_cell{i},par,[0,tout_cell{i}(end)],'log')

        if plt == 2
            print(gcf, '-dpng',['plots/serial_dilution_example_batch_',num2str(i),'.png'],'-r700');
        end

    end

end


end