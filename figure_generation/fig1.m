%FIG1 Generate Figure 1: monoculture collapse under phage therapy.
%
%   Panel A: Model schematic.
%   Panel B: Time course of bacterial and phage density for weak vs. strong
%            growth saturation.
%   Panel C: Crash fold change as a function of phage reproductive number R0^P.
%   Panel D: Crash fold change as a function of multiplicity of infection (MOI).
%
%   Inputs:
%     data/weak_strong_sat_fig_data.mat
%     data/sat_variable_R0_monoculture_fig_data.mat
%     data/sat_variable_MOI_monoculture_fig_data.mat
%     font_config.mat       (provides FontName, LabelFontSize, PanelFontSize)
%     variable_icons/*.jpg  (variable icons drawn on panel B)
%     figs/schematics/monoculture_schematic.pdf  (panel A; rendered to a
%         600 dpi PNG with Ghostscript each time this script runs)
%
%   Dependencies:
%     plotIconFixed.m
%     Ghostscript (gs), available on the system PATH or in a standard
%         Homebrew location
%
%   Output:
%     figs/Fig_monoculture_collapse.pdf
%
%   Run this script from the figure_generation/ directory.

clear; clc

%% Plot settings

load('font_config.mat');  % FontName, LabelFontSize, PanelFontSize

FontSize       = 18;
LegendFontSize = 15;
LineWidth      = 3;
AxisLineWidth  = 2;
MarkerSize     = 10;

% Color palette: (1) purple, (2) magenta - bacteria, (3) orange - phage
colors = [120  94 240;
          220  38 127;
          254  97   0] / 255;
legend_line_color = [0.5 0.5 0.5];

% Shaded region marking densities below 1 per mL
shade_color = [0.7 0.7 0.7];
alpha_val   = 0.4;

% Line styles: weak (solid) vs. strong (dotted) growth saturation
line_styles = {'-', ':'};
leg_labels  = {'Weak growth saturation', 'Strong growth saturation'};

panel_letters = {'a', 'b', 'c', 'd'};

%% Figure setup

figure
pos = get(gcf, 'Position');
pos(3) = 1.3 * pos(3);
pos(4) = 1.5 * pos(4);
set(gcf, 'Position', pos)

%% Panel B: time course for weak vs. strong growth saturation

load('data/weak_strong_sat_fig_data.mat')

back_time = -5;  % Prepend a pre-treatment interval before phage addition
xlims  = [back_time, 34];
ylims  = [1e-1, 1e10];
yticks_vec = [1e0 1e5 1e10];

% Prepend the initial state at back_time, with zero phage before treatment
t_plt1 = [back_time; tout_sat1_inv];
y_plt1 = [yout_sat1_inv(1,:); yout_sat1_inv];
y_plt1(1,3) = 0;

t_plt2 = [back_time; tout_sat2_inv];
y_plt2 = [yout_sat2_inv(1,:); yout_sat2_inv];
y_plt2(1,3) = 0;

% Truncate the strong-saturation bacterial trajectory at extinction (< 1 per mL)
%This reflects the expected behavior had the bacteria actually gone extinct
extinct_ind = find(y_plt2(:,1) < 1);
plt_range2  = 1:extinct_ind(1);

subplot(2,2,1)
patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [ylims(1) ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);

% Stretch panel B across the full figure width, using the bottom two
% subplots (created here) as references for the left and right edges
ref_pos_left  = get(subplot(2,2,3), 'Position');
ref_pos_right = get(subplot(2,2,4), 'Position');
subplot(2,2,1)
pos = get(gca, 'Position');
pos(1) = ref_pos_left(1);
pos(3) = ref_pos_right(1) + ref_pos_right(3) - pos(1);
set(gca, 'Position', pos)
ax_B = gca;

colororder([0 0 0; colors(1,:)])
hold on

% Bacteria
plot(t_plt1, y_plt1(:,1), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt2(plt_range2), y_plt2(plt_range2,1), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt2(extinct_ind(1)), y_plt2(extinct_ind(1),1), 'x', 'Color', colors(2,:), ...
    'MarkerSize', 14, 'LineWidth', 3)

% Phage
plot(t_plt1, y_plt1(:,3), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_plt2(plt_range2), y_plt2(plt_range2,3), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(3,:))

% After bacterial extinction, phage decay at rate d with no
% replication; plot the analytical solution for the remainder
analytical_ind = (extinct_ind(1)+1):length(t_plt2);
t_eff = t_plt2(analytical_ind) - t_plt2(analytical_ind(1));
phage_decay = y_plt2(extinct_ind(1)+1,3) * ...
    exp(-par_sat2_inv.d(par_sat2_inv.P_ind) .* t_eff);
plot(t_plt2(analytical_ind), phage_decay, line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(3,:))

ylim(ylims)

% Two-color y-label: "Bacteria" and "phage" match their line colors
tex_rgb = @(c) sprintf('\\color[rgb]{%.2g,%.2g,%.2g}', c);
ylabel({[tex_rgb(colors(2,:)) 'Bacteria ' tex_rgb([0 0 0]) 'or ' ...
         tex_rgb(colors(3,:)) 'phage'], ...
        [tex_rgb([0 0 0]) ' density (mL^{-1})']}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
set(gca, 'YScale', 'log')
yticks(yticks_vec)
text(-0.15, 1.02, panel_letters{2}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
xlim(xlims)

% Note: setting the axes FontSize rescales existing axis labels, so the
% order of the following calls relative to xlabel/ylabel matters
set(gca, 'FontSize', FontSize, 'FontName', FontName)
xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

% Manual line-style legend (data coordinates)
leg_left    = 10;
leg_top     = 10^(1.5);
line_length = 1;
spacing_x   = 0.1;
spacing_y   = 10^(1.42);
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y - spacing_y;
end

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Variable icons for bacteria (B) and phage (P)
plotIconFixed(gca, 'variable_icons/B_thin.jpg', [-1, 1e5], 35);
plotIconFixed(gca, 'variable_icons/P.jpg', [7.5, 1.5e7], 40);

%% Panel C: crash fold change vs. phage reproductive number R0^P

load('data/sat_variable_R0_monoculture_fig_data.mat')

% Shared by panels C and D
ylims      = [1e-12, 1e0];
yticks_vec = [1e-12, 1e-9, 1e-6, 1e-3, 1e0];

xlims      = [1, 40];
xticks_vec = [1, 10, 20, 30, 40];

subplot(2,2,3)
colororder([0 0 0; colors(1,:)])
hold on

% Sweeps over R0 for weak (solid) and strong (dotted) saturation
plot(squeeze(R0(:,1,1)), squeeze(first_fc(:,1,1)), line_styles{1}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(squeeze(R0(:,1,2)), squeeze(first_fc(:,1,2)), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))

% Markers for the panel B parameter sets (filled: weak, open: strong)
plot(R0_sat1, first_fc_sat1, 'o', 'MarkerFaceColor', colors(2,:), ...
    'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize)
plot(R0_sat2, first_fc_sat2, 'o', 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize, 'LineWidth', 2)

ylim(ylims)
ylabel('Crash fold change', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
yticks(yticks_vec)
text(-0.35, 1.02, panel_letters{3}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
xlim(xlims)
xticks(xticks_vec)
xlabel({'Phage reproductive', 'number, \itR_{\rm0}^P'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'FontSize', FontSize, 'FontName', FontName)
set(gca, 'YScale', 'log')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

%% Panel D: crash fold change vs. MOI

load('data/sat_variable_MOI_monoculture_fig_data.mat')

xlims        = [1e-3, 1e2];
xticks_vec   = [1e-3, 1e-2, 1e-1, 1e0, 1e1, 1e2];
xtick_labels = {'10^{-3}', '10^{-2}', '10^{-1}', '10^{0}', '10^{1}', '10^{2}'};

subplot(2,2,4)
hold on

% Sweeps over MOI for weak (solid) and strong (dotted) saturation
plot(MOI_vec, squeeze(first_fc(:,1,1)), line_styles{1}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(MOI_vec, squeeze(first_fc(:,1,2)), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))

% Markers for the panel B parameter sets (MOI = 2)
plot(2, first_fc_sat1, 'o', 'MarkerFaceColor', colors(2,:), ...
    'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize)
plot(2, first_fc_sat2, 'o', 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize, 'LineWidth', 2)

ylim(ylims)
yticks(yticks_vec)
text(-0.25, 1.02, panel_letters{4}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
xtickangle(0)
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'FontSize', FontSize, 'FontName', FontName)
set(gca, 'YScale', 'log', 'XScale', 'log')
xlabel('MOI', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);

% Manual line-style legend (data coordinates)
leg_left    = 10^(-2.5);
leg_top     = 10^(-2);
line_length = 0.003;
spacing_x   = 0.001;
spacing_y   = 10^(-2.05);
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y - spacing_y;
end

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

%% Panel A: model schematic

% Panels B-D are laid out first; the figure is then extended upward to make
% room for the schematic. Fixing all existing axes (including the icon
% overlays) in pixel units keeps panels B-D unchanged when the figure grows.
% drawnow first so subplot finishes adjusting axes to fit their labels.

% MATLAB cannot read PDFs, so render the schematic to a 600 dpi PNG with
% Ghostscript. MATLAB launched from the macOS Dock may not have Homebrew on
% its PATH, so also check the standard Homebrew install locations.
schematic_pdf = 'figs/schematics/monoculture_schematic.pdf';
schematic_png = 'figs/schematics/monoculture_schematic.png';

gs_candidates = {'gs', '/opt/homebrew/bin/gs', '/usr/local/bin/gs'};
gs_exe = '';
for k = 1:length(gs_candidates)
    if system(['command -v ' gs_candidates{k} ' > /dev/null 2>&1']) == 0
        gs_exe = gs_candidates{k};
        break
    end
end
if isempty(gs_exe)
    error('Ghostscript (gs) not found; it is required to render %s.', schematic_pdf)
end

[gs_status, gs_output] = system(sprintf(['%s -q -dSAFER -dBATCH -dNOPAUSE ' ...
    '-sDEVICE=png16m -r800 -dTextAlphaBits=4 -dGraphicsAlphaBits=4 ' ...
    '-sOutputFile="%s" "%s"'], gs_exe, schematic_png, schematic_pdf));
if gs_status ~= 0
    error('Ghostscript failed to render %s:\n%s', schematic_pdf, gs_output)
end

schematic = imread(schematic_png);

drawnow
set(findall(gcf, 'Type', 'axes'), 'Units', 'pixels')
pos_B   = get(ax_B, 'Position');
fig_pos = get(gcf, 'Position');

top_B      = pos_B(2) + pos_B(4);
top_margin = fig_pos(4) - top_B;  % Reuse panel B's top margin above panel A
schematic_width  = pos_B(3);      % Match panel B's width
schematic_height = schematic_width * size(schematic,1) / size(schematic,2);

extra_height = top_margin + schematic_height;
fig_pos(2) = fig_pos(2) - extra_height;  % Grow downward on screen
fig_pos(4) = fig_pos(4) + extra_height;
set(gcf, 'Position', fig_pos)

axes('Units', 'pixels', ...
    'Position', [pos_B(1), top_B + top_margin, schematic_width, schematic_height])
image(schematic)
axis image off
text(-0.15, 1.02, panel_letters{1}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)

%% Export

exportgraphics(gcf, 'figs/Fig_monoculture_collapse.pdf', 'ContentType', 'vector')
