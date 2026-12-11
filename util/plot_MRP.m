function plot_MRP(tout,yout,par,t_range,axtype)

if ~exist('t_range')
    t_range = [tout(1),tout(end)];
end

if ~exist('axtype')
    axtype = 'log';
end

%pop_min = min(1e-10,0.8*min(par.S(par.S>0)));
min_bacteria = min(min(yout(:,par.B_ind)));
min_phage = min(min((yout(:,par.P_ind)))); 
max_bacteria = max(max(yout(:,par.B_ind)));
max_phage = max(yout(:,par.P_ind)); 
max_N = max(max(yout(:,par.N_ind)));
LineWidth = 1; 

figure
hold on
subplot(2,2,1)
if isfield(par,'lyso_ind')
    semilogy(tout,yout(:,par.lyso_ind),'--','LineWidth',LineWidth)
    hold on
    semilogy(tout,yout(:,(~par.lyso_ind) & par.B_ind),'-','LineWidth',LineWidth)
else
    semilogy(tout,yout(:,par.B_ind),'-','LineWidth',LineWidth)
end
ylabel('Microbe abundance')
set(gca,'FontSize',12)
ylim([min_bacteria,1.4*max_bacteria])
xlim(t_range)
box off
set(gca,'YScale',axtype)


if par.q > 0
    subplot(2,2,2)
    semilogy(tout,yout(:,par.P_ind),'-','LineWidth',LineWidth)
    ylabel('Phage abundance')
    set(gca,'FontSize',12)
    ylim([0.9*min_phage,1.4*max_phage])
    xlim(t_range)
    set(gca,'YScale',axtype)
    box off
end

subplot(2,2,3)
plot(tout,yout(:,par.N_ind),'-','LineWidth',LineWidth)
ylabel('Nutrient concentration')
xlabel('Time')
set(gca,'FontSize',12)
xlim(t_range)
ylim([0,1.4*max_N])
%set(gca,'YScale','log')
box off

subplot(2,2,4)
[~,norm_enzyme_levels] = compute_enzyme_levels(yout,par);
plot(tout,norm_enzyme_levels,'-','LineWidth',LineWidth)
ylabel('Normalized enzyme level')
xlabel('Time')
set(gca,'FontSize',12)
ylim([0,1])
xlim(t_range)
box off

end