function [tout,yout] = run_logistic_ode(par,y0,t_end)

%This is a wrapper scriptt hat runs the logistic growth ODE in log space

log_y0 = log(y0);

logistic_fun = @(t,y) logistic_RHS(t,y,par);

%Set ODE options, non-negativity constraints 
ode_options = odeset('RelTol',1e-10,'AbsTol',1e-10);


%Integrate
[tout,yout_log] = ode15s(logistic_fun,[0,t_end],log_y0,ode_options);

%Convert back to linear space
yout = exp(yout_log);

end