%FIG5 Generate Figure 5: phage therapy under serial dilution.
%
%   Panel A: Serial dilution schematic.
%   Panel B: Crash fold change vs. reproductive ratio R0^P / R0^B.
%   Panel C: Target and phage density, nutrient concentration, and target
%            growth rate for two reproductive ratios.
%   Panel D: Crash fold change vs. competitor density B_{2,0}.
%   Panel E: As in C, for two competitor densities.
%
%   Inputs:
%     data/serial_dilution_variable_R0.mat
%     data/serial_dilution_variable_competitor.mat
%     font_config.mat       (provides FontName, PanelFontSize)
%     variable_icons/*.jpg  (variable icons drawn on panels C and E)
%     figs/schematics/serial_dilution_schematic.pdf  (panel A; rendered to
%         an 800 dpi PNG with Ghostscript each time this script runs)
%
%   Dependencies:
%     plotIconFixed.m
%     tight_subplot.m (third_party_scripts/)
%     Ghostscript (gs), available on the system PATH or in a standard
%         Homebrew location
%
%   Output:
%     figs/Fig_serial_dilution.pdf
%
%   Run this script from the figure_generation/ directory.

clear; clc
addpath('../third_party_scripts')  % tight_subplot

%% Plot settings

load('font_config.mat');  % FontName, GenFontSize, LabelFontSize, PanelFontSize
LabelFontSize = 18;       % Override font_config value for this figure

FontSize       = 18;
LegendFontSize = 15;
LineWidth      = 3;
AxisLineWidth  = 2;
MarkerSize     = 10;
IconWidth      = 25;

% Color palette: (1) purple - nutrient, (2) magenta - target, (3) orange - phage
colors = [120  94 240;
          220  38 127;
          254  97   0] / 255;
shared_nut_color  = [0 158 115] / 255;  % Shared nutrient (panel E)
legend_line_color = [0.5 0.5 0.5];

% Shaded region marking densities below 1 per mL
shade_color = [0.7 0.7 0.7];
alpha_val   = 0.4;

% Line styles: target persists (solid) vs. target is eliminated (dotted)
line_styles = {'-', ':'};

% Shared axis settings for the crash fold change panels (B and D)
fc_ylims        = [1e-12, 1e1];
fc_yticks       = [1e-12, 1e-9, 1e-6, 1e-3, 1e0];
fc_ytick_labels = {'10^{-12}', '10^{-9}', '10^{-6}', '10^{-3}', '10^{0}'};

% Shared axis settings for the density panels (C and E)
density_ylims       = [1e-1, 1e12];
density_yticks      = [1e0 1e5 1e10];
density_ytick_labels = {'10^0', '10^5', '10^{10}'};

% Growth-rate subpanels (C and E)
growth_ylims = [0, 1.5];

panel_letters = {'a', 'b', 'c', 'd', 'e'};

% Semi-transparent boxes grouping the monoculture (B-C) and community (D-E)
% panels
group_labels     = {'Monoculture', 'Community'};
group_colors     = [0.5 0.5 0.5; 0.5 0.5 0.5];
group_face_alpha = 0.05;
group_edge_alpha = 0.6;
group_pad        = 8;    % Pixels between a box and its contents

% Multi-color tex labels
tex_rgb = @(c) sprintf('\\color[rgb]{%.2g,%.2g,%.2g}', c);
density_ylabel = {[tex_rgb(colors(2,:)) 'Target' tex_rgb([0 0 0]) ' and'], ...
    [tex_rgb(colors(3,:)) 'phage ' tex_rgb([0 0 0]) 'density'], '(mL^{-1})'};

%% Figure setup

figure
pos = get(gcf, 'Position');
pos(3) = 1.3 * pos(3);
pos(4) = 1.9 * pos(4);
set(gcf, 'Position', pos)

% 5 x 2 grid. Left column: B, then C's density, nutrient, and growth-rate
% axes; right column: D, then E's. Axes are resized and moved into their
% final positions in the "Layout" section at the end.
%   Row 1: figax(1), figax(2)   - growth-rate subpanels (C, E)
%   Row 2: figax(3), figax(4)   - panels B, D
%   Row 3: figax(5), figax(6)   - unused
%   Row 4: figax(7), figax(8)   - density panels (C, E)
%   Row 5: figax(9), figax(10)  - nutrient subpanels (C, E)
figax = tight_subplot(5, 2, [0.13, 0.2], [0.1, 0.05], [0.18, 0.05]);

axes(figax(5))
axis off
axes(figax(6))
axis off

%% Panel A: serial dilution schematic

% MATLAB cannot read PDFs, so render the schematic to an 800 dpi PNG with
% Ghostscript. MATLAB launched from the macOS Dock may not have Homebrew on
% its PATH, so also check the standard Homebrew install locations.
schematic_pdf = 'figs/schematics/serial_dilution_schematic.pdf';
schematic_png = 'figs/schematics/serial_dilution_schematic.png';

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

% Draw the schematic with its panel letter; the figure is extended upward
% and the schematic positioned at the end of the script, once the other
% panels' layout is final
ax_A = axes;
image(schematic)
axis off
letter_A = text(0, 1, panel_letters{1}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName);

%% Panel B: crash fold change vs. reproductive ratio

load('data/serial_dilution_variable_R0.mat')

% Example simulations shown in panel C
persist_ind = 37;  % R0^P / R0^B = 0.02
extinct_ind_R0 = 131;  % R0^P / R0^B = 0.2

xlims        = [1e-2, 1e0];
xticks_vec   = [1e-2 1e-1 1e0];
xtick_labels = {'10^{-2}', '10^{-1}', '10^0'};

axes(figax(3))
colororder([0 0 0; colors(1,:)])
hold on
plot(R0_ratio, serialdil_fc, '-', 'LineWidth', LineWidth, 'Color', colors(2,:))

ylim(fc_ylims)

ylabel('Crash fold change', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
yticks(fc_yticks)
yticklabels(fc_ytick_labels)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

letter_B = text(-0.2, 1.2, panel_letters{2}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName);
xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
xlabel({'Reproductive ratio, \itR_{\rm0}^P/R_{\rm0}^B'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'YScale', 'log', 'XScale', 'log')

% Markers for the panel C simulations (filled: target persists; open:
% target eliminated, drawn at the bottom of the axis)
plot(R0_ratio(persist_ind), serialdil_fc(persist_ind), 'o', 'MarkerFaceColor', colors(2,:), ...
    'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize)
plot(R0_ratio(extinct_ind_R0), fc_ylims(1), 'o', 'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize, 'LineWidth', 2)

% Switching to log scale re-enables minor ticks, so turn them off again
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel C: dynamics for low vs. high reproductive ratio

t_persist = tout_cell_mono_inv{persist_ind}{1};
y_persist = yout_cell_mono_inv{persist_ind}{1};

t_extinct = tout_cell_mono_inv{extinct_ind_R0}{1};
y_extinct = yout_cell_mono_inv{extinct_ind_R0}{1};

% Truncate the eliminated target trajectory at extinction (< 1 per mL)
extinct_ind = find(y_extinct(:,1) < 1);
plt_range   = 1:extinct_ind(1);

xlims        = [0, 6.5];  % Extends past the last tick so the extinction marker (t = 6.01 h) is visible
xticks_vec   = [0 2 4 6];
xtick_labels = {'0', '2', '4', '6'};
nutrient_ylims        = [1e-4 1e1];
nutrient_yticks       = [1e-4, 1e1];
nutrient_ytick_labels = {'10^{-4}', '10^1'};

% Target and phage density
axes(figax(7))

colororder([0 0 0; colors(1,:)])
hold on
plot(t_persist, y_persist(:,1), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_extinct(plt_range), y_extinct(plt_range,1), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_persist, y_persist(:,3), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_extinct, y_extinct(:,3), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_extinct(extinct_ind(1)), y_extinct(extinct_ind(1),1), 'x', 'Color', colors(2,:), ...
    'MarkerSize', 14, 'LineWidth', 3)

set(gca, 'YScale', 'log')
patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [density_ylims(1) density_ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);
text(-0.2, 1.1, panel_letters{3}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
yticks(density_yticks)
ylim(density_ylims)
yticklabels(density_ytick_labels)

set(gca, 'FontSize', FontSize, 'FontName', FontName)

ylabel(density_ylabel, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
xlim(xlims)
xticks(xticks_vec)

% Manual line-style legend (data coordinates; log-spaced rows)
leg_labels  = {'\itR_{\rm0}^P/R_{\rm0}^B \rm= 0.02', '\itR_{\rm0}^P/R_{\rm0}^B \rm= 0.2'};
leg_left    = 0.2;
leg_top     = 0.5e5;
line_length = 0.4;
spacing_x   = 0.1;
mult_y      = 0.001;
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y * mult_y;
end
set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Nutrient subpanel (mg/L converted to g/L)
axes(figax(9))
hold on
plot(t_persist, y_persist(:,2)/1000, line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(1,:))
plot(t_extinct, y_extinct(:,2)/1000, line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(1,:))
ylim(nutrient_ylims)
ylabel({'Nutrient', 'conc. (g/L)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName, 'Color', colors(1,:))
yticks(nutrient_yticks)
yticklabels(nutrient_ytick_labels)
xlim(xlims)
xticks(xticks_vec)
xticklabels([])
set(gca, 'YScale', 'log')

set(gca, 'TickLabelInterpreter', 'tex')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Target growth-rate subpanel: mu * Y * N / (K + N)
axes(figax(1))

growth_rate = @(N) mu*Y*N ./ (par_mono_inv.K + N);
hold on
plot(t_persist, growth_rate(y_persist(:,2)), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_extinct, growth_rate(y_extinct(:,2)), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(2,:))

xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)

xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

yticks(growth_ylims)
ylim(growth_ylims)
yticklabels(growth_ylims)

ylabel({'Target', 'growth', 'rate (h^{-1})'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel D: crash fold change vs. competitor density

load('data/serial_dilution_variable_competitor.mat')

% Example simulations shown in panel E
extinct_ind_comp = 44;   % B_{2,0} = 1e4
persist_ind_comp = 215;  % B_{2,0} = 1e8

xlims        = [1e3, 1e9];
xticks_vec   = [1e3 1e6 1e9];
xtick_labels = {'10^{3}', '10^6', '10^9'};

axes(figax(4))
hold on
plot(comp_size, serialdil_fc, '-', 'LineWidth', LineWidth, 'Color', colors(2,:))

ylim(fc_ylims)
ylabel('Crash fold change', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
yticks(fc_yticks)
yticklabels(fc_ytick_labels)

text(-0.2, 1.2, panel_letters{4}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
xlabel({'Competitor density, \itB_{\rm2,0}\rm (mL^{-1})'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'YScale', 'log', 'XScale', 'log')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Markers for the panel E simulations (filled: target eliminated;
% open: target persists)
plot(comp_size(extinct_ind_comp), serialdil_fc(extinct_ind_comp), 'o', ...
    'MarkerFaceColor', 'w', 'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize,'LineWidth', 2)
plot(comp_size(persist_ind_comp), serialdil_fc(persist_ind_comp), 'o', ...
    'MarkerFaceColor', colors(2,:), 'MarkerEdgeColor', colors(2,:), 'MarkerSize', MarkerSize, ...
    'LineWidth', 2)
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel E: dynamics for high vs. low competitor density

t_persist = tout_cell_kleb_inv{persist_ind_comp}{1};
y_persist = yout_cell_kleb_inv{persist_ind_comp}{1};

t_extinct = tout_cell_kleb_inv{extinct_ind_comp}{1};
y_extinct = yout_cell_kleb_inv{extinct_ind_comp}{1};

% Truncate the eliminated target trajectory at extinction (< 1 per mL)
extinct_ind = find(y_extinct(:,1) < 1);
plt_range   = 1:extinct_ind(1);

xlims        = [0, 12];
xticks_vec   = [0 3 6 9 12];
xtick_labels = {'0', '3', '6', '9', '12'};
nutrient_ylims        = [1e-4 1e0];
nutrient_yticks       = [1e-4, 1e0];
nutrient_ytick_labels = {'10^{-4}', '10^0'};

% Target and phage density
axes(figax(8))
ylabel(density_ylabel, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)

hold on
plot(t_persist, y_persist(:,1), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_extinct(plt_range), y_extinct(plt_range,1), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_persist, y_persist(:,6), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_extinct, y_extinct(:,6), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_extinct(extinct_ind(1)), y_extinct(extinct_ind(1),1), 'x', 'Color', colors(2,:), ...
    'MarkerSize', 14, 'LineWidth', 3)

set(gca, 'YScale', 'log')
patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [density_ylims(1) density_ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);
text(-0.2, 1.1, panel_letters{5}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
yticks(density_yticks)
ylim(density_ylims)
yticklabels(density_ytick_labels)
set(gca, 'FontSize', FontSize, 'FontName', FontName)
xticks(xticks_vec)
xlim(xlims)
xticklabels([])
set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Manual line-style legend (data coordinates; log-spaced rows)
leg_labels  = {'\itB_{\rm2,0} \rm= 10^8', '\itB_{\rm2,0} \rm= 10^4'};
leg_left    = 0.4;
line_length = 0.8;  % Twice panel C's line length and gap, matching their
spacing_x   = 0.2;  % on-screen size (12 h vs 6 h axis)
leg_top     = 1e3;
mult_y      = 0.02;
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y * mult_y;
end
set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Shared nutrient subpanel (mg/L converted to g/L)
axes(figax(10))
hold on
plot(t_persist, y_persist(:,4)/1000, line_styles{1}, 'LineWidth', LineWidth, 'Color', shared_nut_color)
plot(t_extinct, y_extinct(:,4)/1000, line_styles{2}, 'LineWidth', LineWidth, 'Color', shared_nut_color)
ylim(nutrient_ylims)
ylabel({'Shared', 'nutrient', 'conc. (g/L)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName, 'Color', shared_nut_color)
xlim(xlims)
yticks(nutrient_yticks)
yticklabels(nutrient_ytick_labels)
xticks(xticks_vec)
xticklabels([])

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'YScale', 'log')
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Target growth-rate subpanel: growth on the private (column 3) and shared
% (column 4) nutrients, each mu * Y * N / (K + N)
axes(figax(2))

growth_rate = @(N_private, N_shared) mu(1)*Y*N_private ./ (par_mono_inv.K + N_private) ...
    + mu(1)*Y*N_shared ./ (par_mono_inv.K + N_shared);
hold on
plot(t_persist, growth_rate(y_persist(:,3), y_persist(:,4)), line_styles{1}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_extinct, growth_rate(y_extinct(:,3), y_extinct(:,4)), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))

xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

yticks(growth_ylims)
ylim(growth_ylims)
yticklabels(growth_ylims)
xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

ylabel({'Target', 'growth', 'rate (h^{-1})'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Layout: final axes sizes and positions

fc_height        = 0.15;  % Panels B and D
density_height   = 0.18;  % Density axes of C and E
subpanel_height  = 0.07;  % Nutrient and growth-rate subpanels
subpanel_offset  = 0.12;  % Vertical spacing between stacked axes in C and E
stack_shift      = 0.058; % Raise C and E (with their subpanels) toward B and D

% Panels B and D
for k = [3 4]
    figax(k).Position(4) = fc_height;
end

% Panels C (left column) and E (right column): stack the nutrient and
% growth-rate subpanels beneath the density axes. Icons are placed after
% the final positions are set.
figax(7).Position(2) = figax(7).Position(2) + stack_shift;
figax(7).Position(4) = density_height;
pos_C = figax(7).Position;
plotIconFixed(figax(7), 'variable_icons/B_wide.jpg', [5, 1e5], IconWidth);
plotIconFixed(figax(7), 'variable_icons/P.jpg', [1, 10^(10.5)], IconWidth);

figax(9).Position([1 2 4]) = [pos_C(1), pos_C(2) - subpanel_offset, subpanel_height];
plotIconFixed(figax(9), 'variable_icons/N.jpg', [3, 1e-2], IconWidth);

figax(1).Position([1 2 4]) = [pos_C(1), pos_C(2) - 2*subpanel_offset, subpanel_height];

figax(8).Position(2) = figax(8).Position(2) + stack_shift;
figax(8).Position(4) = density_height;
pos_E = figax(8).Position;
plotIconFixed(figax(8), 'variable_icons/B_wide.jpg', [9, 10^(5.3)], IconWidth);
plotIconFixed(figax(8), 'variable_icons/P.jpg', [0.85, 10^(11.1)], IconWidth);

figax(10).Position([1 2 4]) = [pos_E(1), pos_E(2) - subpanel_offset, subpanel_height];
plotIconFixed(figax(10), 'variable_icons/N2.jpg', [4.5, 10^(-2.4)], IconWidth);

figax(2).Position([1 2 4]) = [pos_E(1), pos_E(2) - 2*subpanel_offset, subpanel_height];

%% Layout: set the bottom margin

% Leave a fixed margin below the bottom subpanels' x-labels, which would
% otherwise extend below the figure (or, after raising C and E, leave
% empty space). Fix all axes (including icon overlays) in pixel units, then
% resize the figure from the bottom and shift everything by the same
% amount, so no axes change size. drawnow first so label extents are up to
% date.
bottom_margin = group_pad + 4;  % Pixels below the lowest x-label

drawnow
all_axes = findall(gcf, 'Type', 'axes');
set(all_axes, 'Units', 'pixels')

label_bottom = Inf;
for k = [1 2]
    xl = figax(k).XLabel;
    xl.Units = 'pixels';
    label_bottom = min(label_bottom, figax(k).Position(2) + xl.Extent(2));
    xl.Units = 'data';
end
extra_height = ceil(bottom_margin - label_bottom);  % Negative trims empty space

fig_pos = get(gcf, 'Position');
fig_pos(2) = max(1, fig_pos(2) - extra_height);
fig_pos(4) = fig_pos(4) + extra_height;
set(gcf, 'Position', fig_pos)
for k = 1:length(all_axes)
    all_axes(k).Position(2) = all_axes(k).Position(2) + extra_height;
end

%% Layout: group boxes around B-C (monoculture) and D-E (community)

% Each box encloses its panels' axes, tick labels (TightInset), axis
% labels, and panel letters, plus a margin. The right column moves right if the
% boxes would overlap, and the figure widens if a box would extend past its
% edges; no axes change size. Boxes are drawn on a background axes behind all panels;
% plot areas stay white.
group_axes    = {[3 7 9 1], [4 8 10 2]};
group_letters = {panel_letters(2:3), panel_letters(4:5)};

drawnow
box_extents = zeros(2, 4);  % [left bottom right top] in figure pixels
for g = 1:2
    ext = [Inf Inf -Inf -Inf];
    for k = group_axes{g}
        p  = figax(k).Position;
        ti = figax(k).TightInset;
        ext = [min(ext(1), p(1) - ti(1)), min(ext(2), p(2) - ti(2)), ...
               max(ext(3), p(1) + p(3) + ti(3)), max(ext(4), p(2) + p(4) + ti(4))];
        % TightInset omits axis labels wider than the axes, so add their extents
        for lbl = [figax(k).XLabel, figax(k).YLabel]
            lbl.Units = 'pixels';
            e = lbl.Extent;
            lbl.Units = 'data';
            if ~isempty(lbl.String)
                ext = [min(ext(1), p(1) + e(1)), min(ext(2), p(2) + e(2)), ...
                       max(ext(3), p(1) + e(1) + e(3)), max(ext(4), p(2) + e(2) + e(4))];
            end
        end
    end
    for L = group_letters{g}
        letter = findobj(gcf, 'Type', 'text', 'String', L{1});
        letter.Units = 'pixels';
        p = letter.Parent.Position;
        e = letter.Extent;
        ext = [min(ext(1), p(1) + e(1)), min(ext(2), p(2) + e(2)), ...
               max(ext(3), p(1) + e(1) + e(3)), max(ext(4), p(2) + e(2) + e(4))];
    end
    box_extents(g,:) = ext + group_pad * [-1 -1 1 1];
end

% If the boxes would overlap or touch, move the right column (axes and icon
% overlays right of the midline between the boxes) right to leave a gap
box_gap = 10;  % Pixels between the two boxes
column_shift = ceil(max(0, box_extents(1,3) + box_gap - box_extents(2,1)));
midline = (box_extents(1,3) + box_extents(2,1)) / 2;
all_axes = findall(gcf, 'Type', 'axes');
for k = 1:length(all_axes)
    if all_axes(k).Position(1) > midline
        all_axes(k).Position(1) = all_axes(k).Position(1) + column_shift;
    end
end
box_extents(2,[1 3]) = box_extents(2,[1 3]) + column_shift;

% Widen the figure if needed to keep a margin outside the boxes
side_margin = 4;
fig_pos = get(gcf, 'Position');
shift_x = ceil(max(0, side_margin - min(box_extents(:,1))));
fig_pos(3) = ceil(max(fig_pos(3) + shift_x, max(box_extents(:,3)) + shift_x + side_margin));
set(gcf, 'Position', fig_pos)
all_axes = findall(gcf, 'Type', 'axes');
for k = 1:length(all_axes)
    all_axes(k).Position(1) = all_axes(k).Position(1) + shift_x;
end
box_extents(:,[1 3]) = box_extents(:,[1 3]) + shift_x;

% Background axes in figure pixel coordinates
ax_bg = axes('Units', 'pixels', 'Position', [0 0 fig_pos(3) fig_pos(4)], ...
    'XLim', [0 fig_pos(3)], 'YLim', [0 fig_pos(4)], 'Visible', 'off');
uistack(ax_bg, 'bottom')
hold(ax_bg, 'on')

corner_radius = 12;  % Pixels
arc = linspace(0, pi/2, 10);
for g = 1:2
    % Rounded rectangle, traced counterclockwise from the bottom-right corner
    x0 = box_extents(g,1); y0 = box_extents(g,2);
    x1 = box_extents(g,3); y1 = box_extents(g,4);
    r  = corner_radius;
    box_x = [x1 - r + r*cos(arc - pi/2), x1 - r + r*cos(arc), ...
             x0 + r + r*cos(arc + pi/2), x0 + r + r*cos(arc + pi)];
    box_y = [y0 + r + r*sin(arc - pi/2), y1 - r + r*sin(arc), ...
             y1 - r + r*sin(arc + pi/2), y0 + r + r*sin(arc + pi)];
    patch(ax_bg, box_x, box_y, group_colors(g,:), ...
        'FaceAlpha', group_face_alpha, 'EdgeColor', group_colors(g,:), ...
        'EdgeAlpha', group_edge_alpha, 'LineWidth', 1.5)

    % Label centered over the box, at the height of its top panel letter
    top_letter = findobj(gcf, 'Type', 'text', 'String', group_letters{g}{1});
    label_y = top_letter.Parent.Position(2) + top_letter.Position(2);
    text(ax_bg, (x0 + x1)/2, label_y, group_labels{g}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', LabelFontSize, 'FontName', FontName, ...
        'Color', group_colors(g,:) * 0.8)
end
box_top = max(box_extents(:,4));

%% Layout: add panel A above panels B and D

% All axes are already in pixel units (see above). Panel A is centered over
% the span from the left edge of panel B's axes to the right edge of panel
% D's, at a fraction of that width and the schematic's native aspect
% ratio, above the group boxes. Its letter sits just left of the
% schematic, at the same height above it as B's letter is above its axes.
% The figure grows upward to fit, so no other axes move.
panel_gap = 25;          % Pixels between the schematic and the group boxes
letter_A_gap = 5;        % Pixels between panel A's letter and the schematic
schematic_scale = 0.8;   % Schematic width as a fraction of the B-D span

pos_B = figax(3).Position;
pos_D = figax(4).Position;
letter_B.Units = 'pixels';
letter_B_rise = letter_B.Position(2) - pos_B(4);        % Letter center above axes top
letter_B_top  = pos_B(2) + letter_B.Extent(2) + letter_B.Extent(4);
letter_half_height = letter_B_top - (pos_B(2) + letter_B.Position(2));

fig_pos    = get(gcf, 'Position');
top_margin = 5;  % Pixels above panel A's letter (export crops whitespace anyway)

span_width       = pos_D(1) + pos_D(3) - pos_B(1);
schematic_width  = schematic_scale * span_width;
schematic_left   = pos_B(1) + (span_width - schematic_width)/2;
schematic_height = schematic_width * size(schematic,1) / size(schematic,2);
schematic_bottom = box_top + panel_gap;
set(ax_A, 'Units', 'pixels', ...
    'Position', [schematic_left, schematic_bottom, schematic_width, schematic_height])

letter_A.Units = 'pixels';
letter_A.HorizontalAlignment = 'right';
letter_A.Position(1:2) = [-letter_A_gap, schematic_height + letter_B_rise];

new_height = schematic_bottom + schematic_height + letter_B_rise ...
    + letter_half_height + top_margin;
extra_height = ceil(new_height - fig_pos(4));
fig_pos(2) = max(1, fig_pos(2) - extra_height);  % Grow downward, staying on screen
fig_pos(4) = fig_pos(4) + extra_height;
set(gcf, 'Position', fig_pos)
drawnow

% The window cannot be taller than the screen allows; if it was capped,
% the top of the figure (panel A) would be cut off
actual_pos = get(gcf, 'Position');
if actual_pos(4) < fig_pos(4)
    warning('Figure height capped at %d px (requested %d px); panel A may be cut off.', ...
        actual_pos(4), fig_pos(4))
end

%% Export

exportgraphics(gcf, 'figs/Fig_serial_dilution.pdf', 'ContentType', 'vector')
