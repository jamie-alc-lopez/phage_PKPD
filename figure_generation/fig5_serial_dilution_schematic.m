%% This script makes the figures for the serial dilution schematic

%% Phage-free culture

clear;clc

load('data/serial_dilution_variable_R0.mat')

%Plotting parameters
FontSize = 25;
LineWidth = 4;
load('font_config.mat');
fig_letter = {'b','b','c','d'};
xlims = [0,4];
figure
pos = get(gcf,'Position');
pos(3) = 0.3*pos(3);
pos(4) = 0.4*pos(4);
set(gcf,'Position',pos)

colors = [120 94 240; 220 38 127; 254 97 0]/255; 

colororder([0 0 0; 0 0 0])

hold on

xlim(xlims)
ylim([1e6 1e11])
xticks([])
yticks([])

plot(tout_cell_mono{1},yout_cell_mono{1}(:,1),'-','LineWidth',LineWidth,'Color',colors(2,:))

set(gca,'LineWidth',LineWidth)
set(gca,'YScale','log')


yyaxis right

plot(tout_cell_mono{1},yout_cell_mono{1}(:,2),'-','LineWidth',LineWidth,'Color',colors(1,:))
ax = gca;
yyaxis right
ax.YAxis(2).Visible = 'off';

xlim(xlims)
ylim([0 3000])
xticks([])
yticks([])
box off

name_vector = 'figs/Fig_phage_free_batch.pdf';
exportgraphics(gcf,name_vector,'ContentType','vector')

%% Phage invasion culture

clear;clc

load('data/serial_dilution_variable_R0.mat')

%Plotting parameters
FontSize = 25;
LineWidth = 4;
xlims = [0,4];
load('font_config.mat');
fig_letter = {'b','b','c','d'};
figure
pos = get(gcf,'Position');
pos(3) = 0.3*pos(3);
pos(4) = 0.4*pos(4);
set(gcf,'Position',pos)

colors = [120 94 240; 220 38 127; 254 97 0]/255; 

colororder([0 0 0; 0 0 0])

hold on

xlim(xlims)
ylim([1e6 1e11])
xticks([])
yticks([])

sim_ind = 36; 

plot(tout_cell_mono_inv{sim_ind}{1},yout_cell_mono_inv{sim_ind}{1}(:,1),'-','LineWidth',LineWidth,'Color',colors(2,:))
plot(tout_cell_mono_inv{sim_ind}{1},yout_cell_mono_inv{sim_ind}{1}(:,3),'-','LineWidth',LineWidth,'Color',colors(3,:))

set(gca,'LineWidth',LineWidth)
set(gca,'YScale','log')


yyaxis right

plot(tout_cell_mono_inv{sim_ind}{1},yout_cell_mono_inv{sim_ind}{1}(:,2),'-','LineWidth',LineWidth,'Color',colors(1,:))
ax = gca;
yyaxis right
ax.YAxis(2).Visible = 'off';

xlim(xlims)
ylim([0 3000])
xticks([])
yticks([])
box off


name_vector = 'figs/Fig_phage_batch.pdf';
exportgraphics(gcf,name_vector,'ContentType','vector')

%% Make growth-dependent lysis schematic

clear;clc

%Plotting parameters
FontSize = 25;
LineWidth = 4;
load('font_config.mat');
figure
pos = get(gcf,'Position');
pos(3) = 0.4*pos(3);
pos(4) = 0.6*pos(4);
set(gcf,'Position',pos)


x = linspace(0,5,100);
K = 1;
plot(x,x./(K+x),'-','LineWidth',LineWidth,'Color',[254 97 0]/255)
hold on
plot([K,K],[0,0.5],'--','LineWidth',LineWidth -1,'Color',[0.5 0.5 0.5])
plot([0,K],[0.5,0.5],'--','LineWidth',LineWidth-1,'Color',[0.5 0.5 0.5])

box off
xlim([0,2])
ylim([0,0.7])
xticks([])
yticks([])

ylabel('Lysis rate','Interpreter','tex',...
    'FontSize',LabelFontSize,'FontName',FontName,'FontSize',FontSize);


xlabel({'Bacterial','growth rate'},'Interpreter','tex',...
    'FontSize',LabelFontSize,'FontName',FontName,'FontSize',FontSize);

set(gca,'LineWidth',LineWidth)


name_vector = 'figs/Fig_inset_gdl.pdf';
exportgraphics(gcf,name_vector,'ContentType','vector')