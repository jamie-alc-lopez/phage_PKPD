%FIG2 Generate Figure 2: phases of phage-induced collapse and their approximation.
%
%   Panel A: (top) Bacterial, phage, and nutrient dynamics across the
%            establishment, initial lysis, and rebound phases;
%            (bottom) per-capita growth, lysis, and dilution rates.
%   Panel B: Crash fold change from simulation vs. the analytical
%            approximation, with and without growth saturation.
%   Panel C: Bacterial time courses across a range of reproductive ratios
%            R0^P / R0^B.
%
%   Inputs:
%     data/variable_saturation_fig_data.mat
%     data/weak_strong_sat_fig_data.mat
%     data/monoculture_sweep_comparison.mat
%     font_config.mat       (provides FontName, GenFontSize, LabelFontSize,
%                            PanelFontSize)
%     variable_icons/*.jpg  (variable icons drawn on panels A and C)
%
%   Dependencies:
%     plotIconFixed.m
%     drawbrace.m (third_party_scripts/)
%
%   Output:
%     figs/Fig_phase_approximation.pdf
%
%   Run this script from the figure_generation/ directory.

clear; clc
addpath('../third_party_scripts')  % drawbrace

%% Plot settings

load('font_config.mat');  % FontName, GenFontSize, LabelFontSize, PanelFontSize

FontSize      = 18;
LineWidth     = 3;
AxisLineWidth = 2;

% Color palette: (1) purple - nutrient, (2) magenta - bacteria, (3) orange - phage
colors = [120  94 240;
          220  38 127;
          254  97   0] / 255;
ref_color      = [0.4 0.4 0.4];  % Phase braces and labels
vline_color    = [0.6 0.6 0.6];  % Dotted vertical reference lines
legend_line_color = [0.5 0.5 0.5];

% Shaded regions: initial lysis phase (panel A) and densities below
% 1 per mL (panel C)
shade_color_phase   = [0.85 0.85 0.85];
shade_color_extinct = [0.9 0.9 0.9];
alpha_val = 0.6;

panel_letters = {'a', 'b', 'c'};

%% Figure setup

figure
pos = get(gcf, 'Position');
pos(3) = 1.8 * pos(3);
pos(4) = 2 * pos(4) * 3/2;
set(gcf, 'Position', pos)

%% Panel A (top): phase breakdown of an example trajectory

load('data/weak_strong_sat_fig_data.mat')

% Phase boundaries (hours from phage addition)
t_estab    = 0;
t_phase1   = 1.04;  % End of initial lysis
t_collapse = 6.27;  % Bacterial minimum (dB/dt = 0)

% Show the last part of the phage-free establishment run, shifted so that
% phage addition occurs at t = 0
estab_window = [6 16];
xlims      = [-estab_window(2) + estab_window(1), 10];
xticks_vec = [-10 -5 0 5 10];
ylims_left   = [1e0, 1e12];
ylims_right  = [0.5e-2, 2e2];
yticks_left  = [1e0 1e5 1e10];
yticks_right = [1e-2, 1e0, 1e2];

estab_plt_ind = tout_sat1 < estab_window(2) & tout_sat1 > estab_window(1);
t_plt = [tout_sat1(estab_plt_ind) - estab_window(2); tout_sat1_inv];
y_plt = [[yout_sat1(estab_plt_ind,:), zeros(sum(estab_plt_ind),1)]; yout_sat1_inv];

subplot(3,2,1)

% Widen across both columns and enlarge slightly
pos = get(gca, 'Position');
pos(3) = 2 * pos(3);
pos(4) = pos(4) * 1.1;
set(gca, 'Position', pos)

colororder([0 0 0; colors(1,:)])
yyaxis left
hold on

plt_ind = t_plt < xlims(2);

yticks(yticks_left)
patch1_x = [0 t_phase1 t_phase1 0];
patch1_y = [1e0 1e0 ylims_left(2) ylims_left(2)];
patch('XData', patch1_x, 'YData', patch1_y, 'FaceColor', shade_color_phase, ...
    'EdgeColor', shade_color_phase, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);

% Bacteria and phage
plot(t_plt(plt_ind), y_plt(plt_ind,1), '-', 'LineWidth', LineWidth, 'Color', colors(2,:))
plot(t_plt(plt_ind), y_plt(plt_ind,3), '-', 'LineWidth', LineWidth, 'Color', colors(3,:))

ylim(ylims_left)

% Two-color y-label: "Bacteria" and "phage" match their line colors
tex_rgb = @(c) sprintf('\\color[rgb]{%.2g,%.2g,%.2g}', c);
ylabel({[tex_rgb(colors(2,:)) 'Bacteria ' tex_rgb([0 0 0]) 'or ' ...
         tex_rgb(colors(3,:)) 'phage'], ...
        [tex_rgb([0 0 0]) 'density (mL^{-1})']}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
set(gca, 'YScale', 'log')

text(-0.12, 1.02, panel_letters{1}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)

% Phase braces and labels above the axes
brace_label_y = ylims_left(2) * 13;
drawbrace([0, ylims_left(2)], [t_phase1 ylims_left(2)], 1e1, ...
    'LineStyle', '-', 'LineWidth', LineWidth, 'Color', ref_color);
drawbrace([t_phase1, ylims_left(2)], [xlims(2) ylims_left(2)], 1e1, ...
    'LineStyle', '-', 'LineWidth', LineWidth, 'Color', ref_color);

text((xlims(1) + t_estab)/2, brace_label_y, 'Bacterial establishment', ...
    'Interpreter', 'tex', 'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', ref_color, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text(t_phase1/2, brace_label_y, {'Initial lysis'}, ...
    'Interpreter', 'tex', 'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', ref_color, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
text((t_phase1 + xlims(2))/2, brace_label_y, 'Rebound', ...
    'Interpreter', 'tex', 'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', ref_color, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');

% Phage addition
plot([0, 0], [1e0, ylims_left(2)], ':', 'Color', vline_color, 'LineWidth', 3)

% Growth-rate annotations along the bacterial and phage curves
text(-6, 10^(5.55), 'R_0^B', 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName, 'Rotation', 15, ...
    'Color', colors(2,:)*0.8, 'HorizontalAlignment', 'center')
text(0.5, 10^(10.2), 'R_0^P', 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName, 'Rotation', 45, ...
    'Color', colors(3,:)*0.8, 'HorizontalAlignment', 'center')
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'FontSize', FontSize, 'FontName', FontName)

% Nutrient on the right axis
yyaxis right
plot(t_plt(plt_ind), y_plt(plt_ind,2), '-', 'LineWidth', LineWidth, 'Color', colors(1,:))
ylim(ylims_right)
yticks(yticks_right)
ylabel({'Nutrient concentration', '(mg/L)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
xlim(xlims)
xticks(xticks_vec)

set(gca, 'FontSize', FontSize, 'FontName', FontName)
set(gca, 'YScale', 'log')
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'Clipping', 'off')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Establishment-phase brace (drawn in right-axis coordinates)
drawbrace([xlims(1), ylims_right(2)], [t_estab ylims_right(2)], 1e1, ...
    'LineStyle', '-', 'LineWidth', LineWidth, 'Color', ref_color);

% Variable icons for nutrient (N), bacteria (B), and phage (P)
plotIconFixed(gca, 'variable_icons/N.jpg', [-4.2, 70], 35);
plotIconFixed(gca, 'variable_icons/B_thin.jpg', [-8, 2.5e0], 35);
plotIconFixed(gca, 'variable_icons/P.jpg', [3.5, 5], 40);

%% Panel A (bottom): per-capita rates for the example trajectory

subplot(3,2,3)

% Widen across both columns, shift up, and shorten
pos = get(gca, 'Position');
pos(2) = 1.25 * pos(2);
pos(3) = 2 * pos(3);
pos(4) = 0.7 * pos(4);
set(gca, 'Position', pos)
hold on

ylims = [0, 8];

patch('XData', patch1_x, 'YData', [ylims(1) ylims(1) ylims(2) ylims(2)], ...
    'FaceColor', shade_color_phase, ...
    'EdgeColor', shade_color_phase, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);

% Dilution rate
plot(t_plt(plt_ind), par_sat1_inv.d(1) * ones(size(t_plt(plt_ind))), '-', ...
    'LineWidth', LineWidth, 'Color', 'k')

% Growth rate: mu * Y * N / (K + N)
plot(t_plt(plt_ind), par_sat1_inv.mu .* par_sat1_inv.Y .* ...
    y_plt(plt_ind,2) ./ (par_sat1_inv.K + y_plt(plt_ind,2)), '-', ...
    'LineWidth', LineWidth, 'Color', colors(2,:))

% Lysis rate: k_ads * P. Insert a zero at t = 0 to show the discontinuity
% at phage addition.
flip_ind = find(diff(sign(t_plt(plt_ind))), 1, 'first');
last_ind = find(plt_ind, 1, 'last');
t_mod = [t_plt(1:flip_ind(1)); 0; t_plt(flip_ind(1)+1:last_ind)];
lysis_mod = par_sat1_inv.k_ads .* y_plt(plt_ind,3);
lysis_mod = [lysis_mod(1:flip_ind(1)); 0; lysis_mod(flip_ind(1)+1:last_ind)];

plot(t_mod, lysis_mod, '-', 'LineWidth', LineWidth, 'Color', colors(3,:))

% Phage addition and bacterial minimum
plot([0, 0], [0, ylims(2)], ':', 'Color', vline_color, 'LineWidth', 3)

plot([t_collapse t_collapse], [0, 2.8], ':', 'Color', vline_color, 'LineWidth', LineWidth)
text(t_collapse, 3.5, '\itdB/dt \rm= 0', 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName, 'Rotation', 0, 'Color', colors(2,:), ...
    'HorizontalAlignment', 'center')
xlim(xlims)
ylim(ylims)
xticks(xticks_vec)

text(2.5, 5.5, 'Lysis', 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName, 'Rotation', 0, 'Color', colors(3,:))
text(-8, 2.4, 'Growth', 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName, 'Rotation', 0, 'Color', colors(2,:))
text(-9, 0.9, 'Dilution', 'Interpreter', 'tex', ...
    'FontSize', FontSize, 'FontName', FontName, 'Rotation', 0, 'Color', 'k')

ylabel({'Growth rate (h^{-1})'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
xlabel('Time from phage addition (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')
set(gca, 'Clipping', 'off')
set(gca, 'FontSize', FontSize, 'FontName', FontName)

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

%% Panel B: simulated vs. analytical crash fold change

load('data/monoculture_sweep_comparison.mat')

% Analytical approximation: monoculture formula without saturation, niche
% formula with saturation
sim_results.combined_analytical_fc = sim_results.first_fc_mono_num;
sim_results.combined_analytical_fc(sim_results.sat == 1) ...
    = sim_results.first_fc_niche(sim_results.sat == 1);

% (1) gold - no saturation, (2) brown - strong saturation; analytical
% curves use a darker shade
approx_colors = [0.88, 0.74, 0.40;
                 0.51, 0.30, 0.30];
analytical_shade = 0.7;

% Width (normalized figure units) removed from each of panels B and C so the
% panel C colorbar label lines up with the nutrient label of panel A
bc_width_trim = 0.0325;

subplot(3,2,5)

% Shift panel up and narrow
pos = get(gca, 'Position');
pos(2) = 1.75 * pos(2);
pos(3) = pos(3) - bc_width_trim;
set(gca, 'Position', pos)

xlims      = [1, 25];
ylims      = [1e-12, 1e0];

results_nosat = sim_results(sim_results.sat == false,:);
results_sat   = sim_results(sim_results.sat == true,:);
hold on

plot(results_nosat.R0, results_nosat.first_fc_numeric, '-', ...
    'LineWidth', LineWidth, 'Color', approx_colors(1,:))
plot(results_nosat.R0, results_nosat.combined_analytical_fc, '--', ...
    'LineWidth', LineWidth, 'Color', approx_colors(1,:)*analytical_shade)

plot(results_sat.R0, results_sat.first_fc_numeric, '-', ...
    'LineWidth', LineWidth, 'Color', approx_colors(2,:))
plot(results_sat.R0, results_sat.combined_analytical_fc, '--', ...
    'LineWidth', LineWidth, 'Color', approx_colors(2,:)*analytical_shade)

xlim(xlims);
ylim(ylims);
xlabel({'Phage reproductive number, \itR_{\rm0}^P'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
ylabel('Crash fold change', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex', 'YScale', 'log')

text(-0.15, 1.13, panel_letters{2}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)

% Curve labels
text(10, 1e-2, 'No saturation', 'Interpreter', 'tex', ...
    'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', 0.9*approx_colors(1,:), 'HorizontalAlignment', 'left', 'Rotation', 360-3)
text(20, 0.5e-10, 'Strong saturation', 'Interpreter', 'tex', ...
    'FontSize', GenFontSize, 'FontName', FontName, ...
    'Color', approx_colors(2,:)*analytical_shade, 'HorizontalAlignment', 'right', ...
    'Rotation', 360-40-3)

% Manual line-style legend (data coordinates)
line_styles = {'-', '--'};
leg_labels  = {'Simulation', 'Analytical'};
leg_left    = 2;
leg_top     = 0.1e-9;
line_length = 2.5;
spacing_x   = 0.3;
spacing_y   = leg_top * 0.9;
curr_y = leg_top;
for k = 1:length(leg_labels)
    plot([leg_left, leg_left + line_length], [curr_y, curr_y], line_styles{k}, ...
        'Color', legend_line_color, 'LineWidth', LineWidth)
    text(leg_left + line_length + spacing_x, curr_y, leg_labels{k}, ...
        'Interpreter', 'tex', 'FontSize', GenFontSize)
    curr_y = curr_y - spacing_y;
end

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Panel C: bacterial dynamics across reproductive ratios

load('data/variable_saturation_fig_data.mat')

% One color per simulation, shading from near-black toward magenta as the
% reproductive ratio R0^P / R0^B increases
n_mult     = 10;
base_color = colors(2,:);
dark_color = [0.1 0.1 0.1];
end_ratio  = 0.1;
ratio_vec    = linspace(end_ratio, 1, n_mult)';
ratio_colors = base_color .* ratio_vec + dark_color .* (1 - ratio_vec);

ylims      = [1e-1, 1e8];
yticks_vec = [1e0 1e4 1e8];
xlims      = [0, 30];

subplot(3,2,6)

colororder([0 0 0; colors(1,:)])
hold on
ylabel({'Cell density', '(CFU/mL)'}, 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName)
set(gca, 'YScale', 'log')
yticks(yticks_vec)
patch_x = [xlims(1) xlims(2) xlims(2) xlims(1)];
patch_y = [ylims(1) ylims(1) 1e0 1e0];
patch('XData', patch_x, 'YData', patch_y, 'FaceColor', shade_color_extinct, ...
    'EdgeColor', shade_color_extinct, 'FaceAlpha', alpha_val, 'EdgeAlpha', alpha_val);
text(-0.15, 1.13, panel_letters{3}, 'Interpreter', 'tex', 'Units', 'normalized', ...
    'FontSize', PanelFontSize, 'FontName', FontName)

% Truncate each trajectory at extinction (< 1 per mL) and mark it with an x
for i = 1:n_mult
    t_plt = tout_inv{i};
    y_plt = yout_inv{i}(:,1);

    extinct_ind = find(y_plt < 1);

    if ~isempty(extinct_ind)
        plt_range = 1:extinct_ind(1);
        t_plt = t_plt(plt_range);
        y_plt = y_plt(plt_range);
        plot(t_plt(extinct_ind(1)), y_plt(extinct_ind(1)), 'x', 'Color', ...
            ratio_colors(i,:), 'MarkerSize', 14, 'LineWidth', 3)
    end

    plot(t_plt, y_plt, '-', 'LineWidth', LineWidth, 'Color', ratio_colors(i,:))
end

plotIconFixed(gca, 'variable_icons/B_thin.jpg', [6.2, 1e5], 35);

ylim(ylims)
xlim(xlims)
colormap(ratio_colors)
h = colorbar('Ticks', [0, 1], 'TickLabels', {'0.1', '10'}, ...
    'TickLabelInterpreter', 'tex');
xlabel(h, 'Reproductive ratio, \itR_{\rm0}^P \rm/ \itR_{\rm0}^B', 'Interpreter', 'tex')

xlabel('Time (hours)', 'Interpreter', 'tex', ...
    'FontSize', LabelFontSize, 'FontName', FontName);
set(gca, 'TickLabelInterpreter', 'tex')

set(gca, 'LineWidth', AxisLineWidth)
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

% Shift panel up, then narrow it and shift it left by the same amount
% removed from panel B, keeping the B-C gap
pos = get(gca, 'Position');
pos(1) = pos(1) - bc_width_trim;
pos(2) = 1.75 * pos(2);
pos(3) = pos(3) - bc_width_trim;
set(gca, 'Position', pos)
set(gca, 'FontSize', FontSize, 'FontName', FontName)

%% Export

exportgraphics(gcf, 'figs/Fig_phase_approximation.pdf', 'ContentType', 'vector')
