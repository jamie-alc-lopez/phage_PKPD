function [tout,yout,yend] = run_MRP_ode_log(par,y0,t_end,integrator)

%This function runs a version of the MRP integrator that simulates the log
%of the abundances. Its inputs and outputs are linear representations

MRP_fun = @(t,y) MRP_RHS_log(t,y,par);

%Set ODE options, no non-negative constraint as we are using logs
ode_options = odeset('RelTol',1e-10,'AbsTol',1e-10);

%Convert IC to log space
log_y0 = log(y0);

%Default to ode15s
if ~exist('integrator')
    integrator = 'ode15s';
end

%Integrate
if strcmp(integrator,'ode15s')
    [tout,log_yout] = ode15s(MRP_fun,[0,t_end],log_y0,ode_options);
elseif strcmp(integrator,'ode45')
    [tout,log_yout] = ode45(MRP_fun,[0,t_end],log_y0,ode_options);
end

%Convert back to linear space
yout = exp(log_yout);
yend = yout(end,:)';

end