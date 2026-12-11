%FIG4 Generate Figure 4: impact of a competitor on phage therapy.
%
%   Panel A: Community model schematic.
%   Panel B: (top) Crash fold change and (bottom) phage reproductive number
%            R0^P as a function of the competitor's private nutrient supply.
%   Panels C-F: Target, competitor, shared nutrient, and phage dynamics for
%            two competitor nutrient supplies and with no competitor.
%
%   Inputs:
%     data/variable_competitor_community_fig_data.mat
%     font_config.mat       (provides FontName, PanelFontSize)
%     variable_icons/*.jpg  (variable icons drawn on panels C-F)
%     figs/schematics/com_schematic.pdf  (panel A; rendered to an 800 dpi
%         PNG with Ghostscript each time this script runs)
%
%   Dependencies:
%     plotIconFixed.m
%     tight_subplot.m, MagInset.m (third_party_scripts/)
%     Ghostscript (gs), available on the system PATH or in a standard
%         Homebrew location
%
%   Output:
%     figs/Fig_community_impact.pdf
%
%   Run this script from the figure_generation/ directory.

clear; clc
close all
addpath('../third_party_scripts')  % tight_subplot, MagInset

%% Plot settings

load('font_config.mat');  % FontName, GenFontSize, LabelFontSize, PanelFontSize

FontSize       = 18;
LegendFontSize = 15;
LineWidth      = 3;
AxisLineWidth  = 2;
MarkerSize     = 12;

% Main palette: (1) purple, (2) magenta - target, (3) orange - phage
main_colors = [120  94 240;
               220  38 127;
               254  97   0] / 255;
% Panels C-F: target, competitor, shared nutrient, phage
plt_colors = [220  38 127;
              230 159   0;
                0 158 115;
              254  97   0] / 255;
legend_line_color = [0.5 0.5 0.5];

% Panel letter position, in normalized axes units
letter_offset = -0.07;
letter_height = 1.25;

panel_letters = {'a', 'b', 'c', 'd', 'e', 'f'};

%% Figure setup

hfig = figure;
pos = get(gcf, 'Position');
pos(3) = 1.3 * pos(3);
pos(4) = 2 * pos(4);
set(gcf, 'Position', pos)

% 4 x 2 grid. Top two rows: A (left), B and its R0 subpanel (right).
% Bottom two rows: C-F.
figax = tight_subplot(4, 2, [0.13, 0.17], [0.08, 0.05], [0.14, 0.05]);

% Left column of the top two rows is left empty; panel A is placed there
axes(figax(1))
axis off

axes(figax(3))
axis off

%% Panel A: model schematic

% MATLAB cannot read PDFs, so render the schematic to an 800 dpi PNG with
% Ghostscript. MATLAB launched from the macOS Dock may not have Homebrew on
% its PATH, so also check the standard Homebrew install locations.
schematic_pdf = 'figs/schematics/com_schematic.pdf';
schematic_png = 'figs/schematics/com_schematic.png';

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

% Draw the schematic with its panel letter; it is positioned at the end of
% the script, once the other panels' layout is final
ax_A = axes;
image(schematic)
axis off
letter_A = text(0, 1, panel_letters{1}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName);

%% Panel B (top): crash fold change vs. competitor nutrient supply

load('data/variable_competitor_community_fig_data.mat')

supply_ind = [56 147];  % Example supplies shown in panels C-F (S3 = 1e-2, 1e1)
d_ind  = 4;        % Dilution rate used throughout
plt_ind    = 6:length(supply_vec);
supply_mult = d*N_S*d_mult(d_ind);
xlims      = [5e-4 1e2];
xticks_vec = [1e-3, 1e-2, 1e-1, 1e0, 1e1,1e2];
ylims      = [1e-8 1e0];
yticks_vec = [1e-8, 1e-6, 1e-4, 1e-2, 1e0];

axes(figax(2))

plot(supply_mult*supply_vec(plt_ind), lowest_fc(plt_ind,d_ind), '-', 'Color', main_colors(2,:), ...
    'LineWidth', LineWidth)
hold on

% No-competitor reference
plot(supply_mult*supply_vec(plt_ind), lowest_fc_mono(plt_ind,d_ind), '--', 'Color', 'k', ...
    'LineWidth', LineWidth, 'HandleVisibility', 'off')

% Markers for the example supplies (filled: S3 = 1e-2, open: S3 = 1e1)
plot(supply_mult*supply_vec(supply_ind(1)), lowest_fc(supply_ind(1),d_ind), ...
    'o', 'MarkerEdgeColor', main_colors(2,:), 'MarkerFaceColor', main_colors(2,:), ...
    'MarkerSize', MarkerSize)
plot(supply_mult*supply_vec(supply_ind(2)), lowest_fc(supply_ind(2),d_ind), ...
    'o', 'MarkerEdgeColor', main_colors(2,:), 'MarkerFaceColor', 'w', ...
    'MarkerSize', MarkerSize, 'LineWidth', 2)

set(gca, 'YScale', 'log', 'XScale', 'log')
ylabel({'Crash fold', 'change'}, 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName)
ylim(ylims)
xlim(xlims)
xticks(xticks_vec)
yticks(yticks_vec)
xticklabels([])

% Curve labels
text(supply_mult*10^(-0.75), 1e-7, 'Strong competitor', 'FontSize', FontSize-2, ...
    'Color', main_colors(2,:), 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle')
text(supply_mult*10^(-3), 10^(-3.5), 'No competitor', 'FontSize', FontSize-2, ...
    'Color', 'k', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle')

text(letter_offset, letter_height, panel_letters{2}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)

% Shift down, closer to the bottom subpanel. The panel letter moves with
% the axes, and panel A is later aligned to it.
B_top_drop = 0.07;  % Figure-normalized
pos = get(gca, 'Position');
pos(2) = pos(2) - B_top_drop;
set(gca, 'Position', pos)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'FontSize', FontSize, 'FontName', FontName)

box off

%% Panel B (bottom): phage reproductive number vs. competitor nutrient supply

axes(figax(4))

ylims      = [1 30];
yticks_vec = [1 10 20 30];

plot(supply_mult*supply_vec(plt_ind), R0_P(plt_ind,d_ind), '-', 'Color', main_colors(3,:), ...
    'LineWidth', LineWidth)
hold on

% No-competitor reference
plot(supply_mult*supply_vec(plt_ind), R0_mono_P(plt_ind,d_ind), '--', 'Color', 'k', ...
    'LineWidth', LineWidth, 'HandleVisibility', 'off')

plot(supply_mult*supply_vec(supply_ind(1)), R0_P(supply_ind(1),d_ind), ...
    'o', 'MarkerEdgeColor', main_colors(3,:), 'MarkerFaceColor', main_colors(3,:), ...
    'MarkerSize', MarkerSize)
plot(supply_mult*supply_vec(supply_ind(2)), R0_P(supply_ind(2),d_ind), ...
    'o', 'MarkerEdgeColor', main_colors(3,:), 'MarkerFaceColor', 'w', ...
    'MarkerSize', MarkerSize, 'LineWidth', 2)

xlabel({'Supply of competitor', 'private nutrient, \itS_{\rm3} \rm(mg/L\cdoth)'}, ...
    'Interpreter', 'tex', 'FontSize', FontSize, 'FontName', FontName)

set(gca, 'YScale', 'linear', 'XScale', 'log')
ylabel({'Phage repro.', 'number, \itR_0^P'}, 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName)
ylim(ylims)
xlim(xlims)
xticks(xticks_vec)
yticks(yticks_vec)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Shift up slightly and shorten, to sit beneath the top subpanel
pos = get(gca, 'Position');
pos(2) = pos(2) * 1.07;
pos(4) = 0.75 * pos(4);
set(gca, 'Position', pos)
set(gca, 'FontSize', FontSize, 'FontName', FontName)

box off

%% Panels C-F: trajectories for the example supplies

ylabels = {{'Target', 'density (mL^{-1})'}, {'Competitor', 'density (mL^{-1})'}, ...
    {'Shared nutrient', 'concentration (mg/L)'}, {'Phage', 'density (mL^{-1})'}};

ylims_panels = {[1e0 1e8], [1e0 1e8], [1e-3, 100], [1e7 1e10]};
yticks_panels = {[1e0 1e2 1e4 1e6 1e8], [1e0 1e2 1e4 1e6 1e8], ...
    [1e-3 1e-2 1e-1 1e0 1e1 1e2], [1e7 1e8 1e9 1e10]};
ytick_labels_panels = {{'10^0', '10^2', '10^4', '10^6', '10^8'}, ...
    {'10^0', '10^2', '10^4', '10^6', '10^8'}, ...
    {'10^{-3}', '10^{-2}', '10^{-1}', '10^{0}', '10^{1}', '10^{2}'}, ...
    {'10^7', '10^8', '10^9', '10^{10}'}};

t_range    = [0, 15];
xticks_vec = [0 5 10 15];

% State-variable columns for each panel (target, competitor, shared
% nutrient, phage). The monoculture has no competitor (0).
state_var_ind      = [1 2 4 6];
mono_state_var_ind = [1 0 3 5];

% Solid: S3 = 1e-2, dotted: S3 = 1e1
supply_line_styles = {'-', ':'};

% Community dynamics
for j = 1:length(supply_ind)
    for i = 1:length(state_var_ind)
        axes(figax(4+i))
        hold on
        plot(tout_inv{supply_ind(j),d_ind}, ...
            yout_inv{supply_ind(j),d_ind}(:,state_var_ind(i)), supply_line_styles{j}, ...
            'Color', plt_colors(i,:), 'LineWidth', LineWidth);
    end
end

% Monoculture (no competitor) dynamics
for i = 1:length(mono_state_var_ind)
    if mono_state_var_ind(i) > 0
        axes(figax(4+i))
        hold on
        plot(tout_mono_inv{1,d_ind}, ...
            yout_mono_inv{1,d_ind}(:,mono_state_var_ind(i)), '--', ...
            'Color', 'k', 'LineWidth', LineWidth);
    end
end

% Manual line-style legend in the competitor panel (data coordinates;
% log-spaced rows)
axes(figax(6))

leg_line_styles = {':', '-', '--'};
leg_labels  = {'\itS_{\rm3} \rm= 10^{1}', '\itS_{\rm3} \rm= 10^{-2}', 'No comp.'};
leg_left    = 6;
leg_top     = 10^(4.5);
line_length = 2.5;
spacing_x   = 0.5;
mult_y      = 0.02;
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], leg_line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y * mult_y;
end

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Axes formatting, panel letters, and variable icons for panels C-F
icons = {'B_wide', 'B2', 'N2', 'P'};
icon_coords = [2, 1e2;
               2, 10^(4.5);
               5, 10^(-0.7);
               2, 10^(7.6)];

for i = 1:length(state_var_ind)
    axes(figax(4+i))
    set(gca, 'YScale', 'log')
    xlim(t_range)
    ylim(ylims_panels{i})
    yticks(yticks_panels{i})
    yticklabels(ytick_labels_panels{i})

    xlabel('Time (hours)')
    xticks(xticks_vec);
    xticklabels(xticks_vec);

    ylabel(ylabels{i})

    set(gca, 'FontSize', FontSize, 'FontName', FontName)

    % Panel C's letter is added after its inset, which would otherwise copy it
    if i > 1
        text(letter_offset, letter_height, panel_letters{i+2}, 'Interpreter', 'tex', ...
            'Units', 'normalized', 'FontSize', PanelFontSize, 'FontName', FontName)
    end

    plotIconFixed(gca, ['variable_icons/', icons{i}, '.jpg'], icon_coords(i,:), 25);

    set(gca, 'LineWidth', AxisLineWidth)
    set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
end

% Zoomed inset of the first hour of the target dynamics (panel C)
MagInset(hfig, figax(5), [0 1 1e6 1e8], [3 7 1e8 1e11], {'NW','NW'; 'SE','SE'})
set(gca, 'YScale', 'log', 'XScale', 'linear')
set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
% No ticks or tick labels on the inset (MagInset leaves it as the current axes)
xticks([])
yticks([])

text(figax(5), letter_offset, letter_height, panel_letters{3}, 'Interpreter', 'tex', ...
    'Units', 'normalized', 'FontSize', PanelFontSize, 'FontName', FontName)

%% Panel A: position schematic

% Place the schematic left of panel B, spanning from the left edge of panel
% C's y-label to just before panel B's y-labels, at its native aspect
% ratio. The panel letter sits in the same column as C and the same row as B.
pos_B = get(figax(2), 'Position');
pos_C = get(figax(5), 'Position');
letter_x = pos_C(1) + letter_offset*pos_C(3);  % Matches panel C's letter
letter_y = pos_B(2) + letter_height*pos_B(4);  % Matches panel B's letter

ylabel_C = figax(5).YLabel;
ylabel_C.Units = 'normalized';
box_left = pos_C(1) + ylabel_C.Extent(1)*pos_C(3);   % Left edge of C's y-label
ylabel_C.Units = 'data';

% Right edge: just before the leftmost of panel B's two y-labels
box_right = Inf;
for k = [2 4]
    ylabel_B = figax(k).YLabel;
    ylabel_B.Units = 'normalized';
    pos_k = get(figax(k), 'Position');
    box_right = min(box_right, pos_k(1) + ylabel_B.Extent(1)*pos_k(3));
    ylabel_B.Units = 'data';
end
box_right = box_right - 0.02;

fig_pos = get(gcf, 'Position');
fig_aspect = fig_pos(3) / fig_pos(4);
img_aspect = size(schematic,2) / size(schematic,1);

% Top edge sits slightly below the top of the panel letter
schematic_drop   = 0.04;  % Figure-normalized
schematic_top    = letter_y + 0.5*PanelFontSize/fig_pos(4) - schematic_drop;
schematic_width  = box_right - box_left;
schematic_height = schematic_width * fig_aspect / img_aspect;
set(ax_A, 'Position', [box_left, schematic_top - schematic_height, ...
                       schematic_width, schematic_height])
letter_A.Position(1:2) = [(letter_x - ax_A.Position(1)) / ax_A.Position(3), ...
                          (letter_y - ax_A.Position(2)) / ax_A.Position(4)];

%% Export

exportgraphics(gcf, 'figs/Fig_community_impact.pdf', 'ContentType', 'vector')
