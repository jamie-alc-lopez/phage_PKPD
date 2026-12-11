%FIG3 Generate Figure 3: phage therapy in the presence of resistance.
%
%   Panel A: Model schematic with a resistant strain.
%   Panel B: Sensitive, resistant, phage, and nutrient dynamics with de novo
%            resistance vs. no resistance.
%   Panel C: As in B, with pre-existing resistance (1%).
%   Panel D: Resistant density over time across MOI.
%   Panel E: Sensitive density over time across initial resistant fractions.
%   Panel F: Crash fold change with vs. without resistance.
%
%   Inputs:
%     data/resistance_example_fig_data.mat
%     data/MOI_vs_resistance_emergence.mat
%     data/res_frac_vs_resistance_emergence.mat
%     data/resistance_sweep_data.mat
%     font_config.mat       (provides FontName, GenFontSize, PanelFontSize)
%     variable_icons/*.jpg  (variable icons drawn on panels B, D, and E)
%     figs/schematics/res_schematic.pdf  (panel A; rendered to an 800 dpi
%         PNG with Ghostscript each time this script runs)
%
%   Dependencies:
%     plotIconFixed.m
%     tight_subplot.m (third_party_scripts/)
%     Ghostscript (gs), available on the system PATH or in a standard
%         Homebrew location
%
%   Output:
%     figs/Fig_resistance.pdf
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
IconWidth      = 25;

% Color palette: (1) purple - nutrient, (2) magenta - sensitive bacteria,
% (3) orange - phage
colors = [120  94 240;
          220  38 127;
          254  97   0] / 255;
res_color = [100 143 255] / 255;  % Resistant bacteria
legend_line_color = [0.5 0.5 0.5];

% Panel F: (1) gold - pre-existing, (2) teal - de novo resistance
ic_colors = [225 190 106;
              64 176 166] / 255;

% Shaded region marking densities below 1 per mL
shade_color = [0.7 0.7 0.7];
alpha_val   = 0.4;

% Shared axis settings for the time-course panels
density_ylims       = [1e-1, 1e11];
density_yticks      = [1e0 1e5 1e10];
density_yticklabels = {'10^0', '10^5', '10^{10}'};
nutrient_ylims       = [0.5e-2, 2e2];
nutrient_yticks      = [1e-2, 1e0, 1e2];
nutrient_yticklabels = {'10^{-2}', '10^0', '10^2'};

% Line styles: no resistance (dotted) vs. with resistance (solid)
line_styles = {':', '-'};

% Colorbar gradients (panels D and E) shade toward near-black
dark_color = [0.2 0.2 0.2];
end_ratio  = 0.1;

panel_letters = {'a', 'b', 'c', 'd', 'e', 'f'};

% Two-color tex labels
tex_rgb = @(c) sprintf('\\color[rgb]{%.2g,%.2g,%.2g}', c);

%% Figure setup

figure
pos = get(gcf, 'Position');
pos(3) = 2 * pos(3);
pos(4) = 1.6 * pos(4);
set(gcf, 'Position', pos)

% 3 x 3 grid. Top row: A, B, C. Middle row: nutrient subpanels for B and C,
% shortened and shifted up beneath them. Bottom row: D, E, F.
figax = tight_subplot(3, 3, [0.1, 0.12], [0.08, 0.05], [0.13, 0.13]);

nutrient_height_frac = 0.4;
nutrient_shift       = 0.15;

% Move the bottom row (D-F) up to close the gap left below the shortened
% nutrient subpanels
bottom_row_shift = 0.065;
for k = 7:9
    figax(k).Position(2) = figax(k).Position(2) + bottom_row_shift;
end

% Move the right column (C, its nutrient subpanel, and F) left so the gap
% between the middle and right columns matches the gap between the left
% and middle columns
right_col_shift = 0.031;
for k = [3 6 9]
    figax(k).Position(1) = figax(k).Position(1) - right_col_shift;
end

% Left column of the top two rows is left empty; panel A is placed there
axes(figax(1))
axis off
axes(figax(4))
axis off

%% Panel A: model schematic

% MATLAB cannot read PDFs, so render the schematic to an 800 dpi PNG with
% Ghostscript. MATLAB launched from the macOS Dock may not have Homebrew on
% its PATH, so also check the standard Homebrew install locations.
schematic_pdf = 'figs/schematics/res_schematic.pdf';
schematic_png = 'figs/schematics/res_schematic.png';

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
% the script, once panel D's colorbar has fixed D's final layout
ax_A = axes;
image(schematic)
axis off
letter_A = text(0, 1, panel_letters{1}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName);

%% Panel B: de novo resistance

load('data/resistance_example_fig_data.mat')

back_time = -0.5;  % Prepend a pre-treatment interval before phage addition
xlims = [back_time, 18];
xticks_vec   = [0 6 12 18];
xtick_labels = {'0', '6', '12', '18'};

% Prepend the initial state at back_time, with zero phage (and zero
% resistant bacteria for de novo resistance) before treatment
t_plt = [back_time; tout_inv];
y_plt = [yout_inv(1,:); yout_inv];
y_plt(1,3) = 0;

t_plt_res = [back_time; tout_res];
y_plt_res = [yout_res(1,:); yout_res];
y_plt_res(1,4) = 0;
y_plt_res(1,2) = 0;

axes(figax(2))

colororder([0 0 0; colors(1,:)])
hold on
% Sensitive bacteria, phage, and resistant bacteria
plot(t_plt, y_plt(:,1), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt_res, y_plt_res(:,1), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt, y_plt(:,3), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_plt_res, y_plt_res(:,4), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_plt_res, y_plt_res(:,2), line_styles{2}, 'LineWidth', LineWidth, 'Color', res_color)

% Three-color y-label matching the sensitive, resistant, and phage lines
ylabel({[tex_rgb(colors(2,:)) 'Sensitive' tex_rgb([0 0 0]) ', ' ...
         tex_rgb(res_color) 'resistant' tex_rgb([0 0 0]) ', and '], ...
        [tex_rgb(colors(3,:)) 'phage ' tex_rgb([0 0 0]) 'density (mL^{-1})']}, ...
    'Interpreter', 'tex', 'FontSize', LabelFontSize, 'FontName', FontName)
set(gca, 'YScale', 'log')
patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [density_ylims(1) density_ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);
text(-0.2, 1.15, panel_letters{2}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
yticks(density_yticks)
ylim(density_ylims)
yticklabels(density_yticklabels)

% Manual line-style legend (data coordinates; log-spaced rows)
leg_labels  = {'No resistance', '\itde novo'};
leg_left    = 6;
leg_top     = 1e11;
line_length = 1.5;
spacing_x   = 0.5;
mult_y      = 0.1;
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y * mult_y;
end

% Variable icons for phage (P), sensitive (B), and resistant (Br) bacteria
plotIconFixed(gca, 'variable_icons/P.jpg', [3.5, 4e7], IconWidth);
plotIconFixed(gca, 'variable_icons/B_wide.jpg', [0.95, 0.3e3], IconWidth);
plotIconFixed(gca, 'variable_icons/Br.jpg', [8.5, 2e3], IconWidth);

set(gca, 'FontSize', FontSize, 'FontName', FontName)
set(gca, 'TickLabelInterpreter', 'tex')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
xlim(xlims)
xticks(xticks_vec)
xticklabels([])

% Nutrient subpanel
axes(figax(5))

pos = get(gca, 'Position');
pos(4) = nutrient_height_frac * pos(4);
pos(2) = pos(2) + nutrient_shift;
set(gca, 'Position', pos)

hold on
plot(t_plt, y_plt(:,2), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(1,:))
plot(t_plt_res, y_plt_res(:,3), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(1,:))
ylim(nutrient_ylims)

xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
set(gca, 'YScale', 'log')

yticks(nutrient_yticks)
yticklabels(nutrient_yticklabels)
ylabel({'Nutrient', 'conc. (mg/L)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName, 'Color', colors(1,:))
xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

plotIconFixed(gca, 'variable_icons/N.jpg', [5.5, 0.4e1], IconWidth);
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel C: pre-existing resistance

% No-resistance trajectory (t_plt, y_plt) is reused from panel B
t_plt_res_pre = [back_time; tout_res_pre];
y_plt_res_pre = [yout_res_pre(1,:); yout_res_pre];
y_plt_res_pre(1,4) = 0;

% Truncate the sensitive trajectory at extinction (< 1 per mL)
extinct_ind   = find(y_plt_res_pre(:,1) < 1);
plt_range_pre = 1:extinct_ind(1);

axes(figax(3))

colororder([0 0 0; colors(1,:)])
hold on
plot(t_plt, y_plt(:,1), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt_res_pre(plt_range_pre), y_plt_res_pre(plt_range_pre,1), line_styles{2}, ...
    'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt, y_plt(:,3), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_plt_res_pre, y_plt_res_pre(:,4), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(3,:))
plot(t_plt_res_pre, y_plt_res_pre(:,2), line_styles{2}, 'LineWidth', LineWidth, 'Color', res_color)
plot(t_plt_res_pre(extinct_ind(1)), y_plt_res_pre(extinct_ind(1),1), 'x', ...
    'Color', colors(2,:), 'MarkerSize', 14, 'LineWidth', 3)

set(gca, 'YScale', 'log')
patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [density_ylims(1) density_ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);
text(-0.2, 1.15, panel_letters{3}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
yticks(density_yticks)
ylim(density_ylims)
yticklabels(density_yticklabels)

% Manual line-style legend (same layout as panel B)
leg_labels = {'No resistance', 'Pre-existing (1%)'};
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', LegendFontSize)
    curr_y = curr_y * mult_y;
end

set(gca, 'TickLabelInterpreter', 'tex')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
xlim(xlims)
xticks(xticks_vec)
xticklabels([])
set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Nutrient subpanel
axes(figax(6))

pos = get(gca, 'Position');
pos(4) = nutrient_height_frac * pos(4);
pos(2) = pos(2) + nutrient_shift;
set(gca, 'Position', pos)

hold on
plot(t_plt, y_plt(:,2), line_styles{1}, 'LineWidth', LineWidth, 'Color', colors(1,:))
plot(t_plt_res_pre, y_plt_res_pre(:,3), line_styles{2}, 'LineWidth', LineWidth, 'Color', colors(1,:))
ylim(nutrient_ylims)

xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
set(gca, 'YScale', 'log')

yticks(nutrient_yticks)
yticklabels(nutrient_yticklabels)
xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Annotation: the nutrient is depleted earlier than with de novo resistance
text(5, 1e0, {'Pre-existing mutant', 'depletes faster'}, 'Interpreter', 'tex', ...
    'FontSize', LegendFontSize, 'FontName', FontName, 'Color', colors(1,:), ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle')

%% Panel D: resistant dynamics across MOI

load('data/MOI_vs_resistance_emergence.mat')

xlims        = [0, 60];
xticks_vec   = [0, 20, 40, 60];
xtick_labels = {'0', '20', '40', '60'};
ylims        = [1e-1, 1e10];

axes(figax(7))
hold on

% One color per MOI, shading from blue (low MOI) toward near-black (high MOI)
n_moi = n1;
ratio_vec  = linspace(end_ratio, 1, n_moi)';
MOI_colors = res_color .* ratio_vec + dark_color .* (1 - ratio_vec);

for i = 1:n_moi
    plot(tout_res{i}, yout_res{i}(:,2), '-', ...
        'LineWidth', LineWidth, 'Color', MOI_colors(n_moi-i+1,:))
end

h1 = colorbar;
h1.Ticks = [0, 0.5, 1];
h1.TickLabels = {'10^{-2}', '10^0', '10^2'};
h1.Title.String = 'MOI';
colormap(figax(7), flipud(MOI_colors))

ylabel({[tex_rgb(res_color) 'Resistant'], 'density (mL^{-1})'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);

letter_D = text(-0.25, 1.25, panel_letters{4}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName);
xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
ylim(ylims);
yticks(density_yticks)
yticklabels(density_yticklabels)

set(gca, 'YScale', 'log')
xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);

patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [density_ylims(1) density_ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

plotIconFixed(gca, 'variable_icons/Br.jpg', [10, 10^(8.5)], IconWidth);
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel E: sensitive dynamics across initial resistant fractions

load('data/res_frac_vs_resistance_emergence.mat')

axes(figax(8))

xlims        = [0, 18];
xticks_vec   = [0, 6, 12, 18];
xtick_labels = {'0', '6', '12', '18'};
ylims        = [1e-1, 1e10];

% One color per resistant fraction, shading from magenta toward near-black
n_frac_plt  = 10;
base_color  = colors(2,:);
ratio_vec   = linspace(end_ratio, 1, n_frac_plt)';
abun_colors = base_color .* ratio_vec + dark_color .* (1 - ratio_vec);

hold on
% No-resistance reference
plot(tout_inv, yout_inv(:,1), ':', 'LineWidth', LineWidth, 'Color', base_color)

% Truncate each trajectory at extinction (< 1 per mL) and mark it with an x
for i = 1:n_frac_plt
    line_color  = abun_colors(n_frac_plt-i+1,:);
    extinct_ind = find(yout_res{i}(:,1) < 1);

    if ~isempty(extinct_ind)
        plt_range = 1:extinct_ind(1);
        plot(tout_res{i}(extinct_ind(1)), yout_res{i}(extinct_ind(1),1), 'x', ...
            'Color', line_color, 'MarkerSize', 14, 'LineWidth', 3)
    else
        plt_range = 1:length(yout_res{i}(:,1));
    end
    plot(tout_res{i}(plt_range), yout_res{i}(plt_range,1), '-', ...
        'LineWidth', LineWidth, 'Color', line_color)
end

h = colorbar;
h.Title.String = {'Res.', 'fraction'};
h.Ticks = [0, 1];
h.TickLabels = {'10^{-7}', '10^{-1}'};
colormap(figax(8), flipud(abun_colors))

text(-0.25, 1.25, panel_letters{5}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)
xlim(xlims)
xticks(xticks_vec)
xticklabels(xtick_labels)
ylim(ylims);
yticks(density_yticks)
yticklabels(density_yticklabels)
ylabel({[tex_rgb(colors(2,:)) 'Sensitive'], [tex_rgb(colors(2,:)) 'density (mL^{-1})']}, ...
    'Interpreter', 'tex', 'FontSize', LabelFontSize, 'FontName', FontName);

set(gca, 'YScale', 'log')
xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);

patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [density_ylims(1) density_ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color, ...
    'EdgeColor', shade_color, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

plotIconFixed(gca, 'variable_icons/B_wide.jpg', [3, 10^(8.5)], IconWidth);

set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel F: crash fold change with vs. without resistance

load('data/resistance_sweep_data.mat')

lims       = [1e-10, 1e0];
ticks_vec  = [1e-10, 1e-5, 1e0];

axes(figax(9))

% 1:1 reference (resistance has no effect)
plot(lims, lims, 'k--', 'LineWidth', LineWidth)
hold on
plot(sim_results.first_fc_numeric, sim_results.first_denovo_res_total, '-', ...
    'Color', ic_colors(2,:), 'LineWidth', LineWidth);
plot(sim_results.first_fc_numeric, sim_results.first_pre_res_total, '-', ...
    'Color', ic_colors(1,:), 'LineWidth', LineWidth);

xticks(ticks_vec)
yticks(ticks_vec)

xlim(lims);
ylim(lims);
xlabel({'Fold change (no res.)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
ylabel({'Fold change (with res.)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

text(-0.1, 1.25, panel_letters{6}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)

% Curve labels
text(1e-9, 1e0, 'Pre-existing (1%)', 'Interpreter', 'tex', ...
    'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', 0.9*ic_colors(1,:), 'HorizontalAlignment', 'left', 'Rotation', 0)
text(1e-0, 1e-4, '\itde novo', 'Interpreter', 'tex', ...
    'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', ic_colors(2,:)*0.7, 'HorizontalAlignment', 'right', 'Rotation', 0)
box off

set(gca, 'XScale', 'log', 'YScale', 'log')
set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel A: position schematic

% Place the schematic left of panel B, spanning from the left edge of panel
% D's y-label to just before panel B's y-label, at its native aspect ratio.
% The panel letter sits in the same column as D and the same row as B and C.
pos_B = get(figax(2), 'Position');
pos_D = get(figax(7), 'Position');
letter_x = pos_D(1) + letter_D.Position(1)*pos_D(3);  % Matches panel D's letter
letter_y = pos_B(2) + 1.15*pos_B(4);                  % Matches panel B's letter

ylabel_D = figax(7).YLabel;
ylabel_D.Units = 'normalized';
box_left = pos_D(1) + ylabel_D.Extent(1)*pos_D(3);    % Left edge of D's y-label
ylabel_D.Units = 'data';
box_right = 0.32;

fig_pos = get(gcf, 'Position');
fig_aspect = fig_pos(3) / fig_pos(4);
img_aspect = size(schematic,2) / size(schematic,1);

% Top edge sits slightly below the top of the panel letter
schematic_drop   = 0.06;  % Figure-normalized
schematic_top    = letter_y + 0.5*PanelFontSize/fig_pos(4) - schematic_drop;
schematic_width  = box_right - box_left;
schematic_height = schematic_width * fig_aspect / img_aspect;
set(ax_A, 'Position', [box_left, schematic_top - schematic_height, ...
                       schematic_width, schematic_height])
letter_A.Position(1:2) = [(letter_x - ax_A.Position(1)) / ax_A.Position(3), ...
                          (letter_y - ax_A.Position(2)) / ax_A.Position(4)];

%% Export

exportgraphics(gcf, 'figs/Fig_resistance.pdf', 'ContentType', 'vector')
