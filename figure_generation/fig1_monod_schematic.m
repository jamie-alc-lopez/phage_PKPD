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
plot(x,x./(K+x),'-','LineWidth',LineWidth,'Color',[220 38 127]/255)
hold on
plot([K,K],[0,0.5],'--','LineWidth',LineWidth -1,'Color',[0.5 0.5 0.5])
plot([0,K],[0.5,0.5],'--','LineWidth',LineWidth-1,'Color',[0.5 0.5 0.5])

box off
xlim([0,4])
ylim([0,1])
xticks([])
yticks([])

ylabel('Growth rate','Interpreter','tex',...
    'FontSize',LabelFontSize,'FontName',FontName,'FontSize',FontSize);


xlabel({'Nutrient', 'concentration'},'Interpreter','tex',...
    'FontSize',LabelFontSize,'FontName',FontName,'FontSize',FontSize);

set(gca,'LineWidth',LineWidth)


name_vector = 'figs/Fig_inset_monod.pdf';
exportgraphics(gcf,name_vector,'ContentType','vector')