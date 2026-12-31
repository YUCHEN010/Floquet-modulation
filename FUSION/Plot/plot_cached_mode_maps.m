% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   plot_cached_mode_maps.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Renders 2D modal electric-field |E| slices (XZ or XY) inside a
%   tiledlayout from either a cached FieldMap struct (pure MATLAB, zero
%   COMSOL required) or a live COMSOL Model via getModalFields.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function ax_maps = plot_cached_mode_maps(FieldMap, max_modes, t_parent, fontName, fontSize, scale_clip)
    if nargin < 6 || isempty(scale_clip)
        if strcmpi(FieldMap.plane, 'XY'), scale_clip = 0.9; else, scale_clip = 0.8; end
    end

    color_nodes = [5,48,97; 33,102,172; 67,147,195; 146,197,222; 247,247,247; ...
                   244,165,130; 214,96,77; 178,24,43; 103,0,31] / 255;
    custom_cmap = interp1(linspace(0,1,size(color_nodes,1)), color_nodes, linspace(0,1,256)', 'pchip');

    n_plot = min(max_modes, numel(FieldMap.Eabs));
    is_xy = strcmpi(FieldMap.plane, 'XY');
    is_grid3 = (n_plot > 4); % e.g., Bowtie 12 modes in 3 columns
    clim_max = 0;
    for i = 1:n_plot
        vals = double(FieldMap.Eabs{i}(:));
        if is_grid3
            % Robust 99.5th-percentile peak (toolbox-free) prevents single-pixel
            % corner spikes in dark high-order modes from crushing all other maps
            sv = sort(vals);
            lm = sv(max(1, round(0.995 * numel(sv)))) * 1.45;
        else
            lm = max(vals);
        end
        if lm > clim_max, clim_max = lm; end
    end
    clim_max = max(clim_max * scale_clip, eps);

    ax_maps = gobjects(1, n_plot);
    for i = 1:n_plot
        ax = nexttile(t_parent);
        ax_maps(i) = ax;
        PlotData = double(FieldMap.Eabs{i});
        surf(ax, FieldMap.U_nm, FieldMap.V_nm, PlotData, 'LineStyle', 'none');
        view(ax, 2); shading(ax, 'interp'); axis(ax, 'image');
        colormap(ax, custom_cmap);
        clim(ax, [0, clim_max]);

        if is_grid3
            fs_local = max(fontSize - 4, 9);
            set(ax, 'FontSize', fs_local, 'FontName', fontName, 'LineWidth', 0.8, 'TickDir', 'out', 'Box', 'on');
            if mod(i-1, 3) == 0
                ylabel(ax, 'y (nm)', 'FontSize', fs_local, 'FontName', fontName);
            else
                set(ax, 'YTickLabel', []);
            end
            if i > n_plot - 3
                xlabel(ax, 'x (nm)', 'FontSize', fs_local, 'FontName', fontName);
            else
                set(ax, 'XTickLabel', []);
            end
        else
            set(ax, 'FontSize', fontSize, 'FontName', fontName, 'LineWidth', 1, 'TickDir', 'out', 'Box', 'on');
            if is_xy
                ylabel(ax, 'y (nm)', 'FontSize', fontSize, 'FontName', fontName);
            else
                ylabel(ax, 'z (nm)', 'FontSize', fontSize, 'FontName', fontName);
            end
            if i < n_plot
                set(ax, 'XTickLabel', []);
            else
                xlabel(ax, 'x (nm)', 'FontSize', fontSize, 'FontName', fontName);
            end
        end
    end

    cb = colorbar(ax, 'westoutside');
    cb.Label.String = 'Electric field |E|';
    cb.Label.FontSize = fontSize;
    cb.Label.FontName = fontName;
    cb.TickDirection = 'in';
    cb.FontSize = fontSize;
    cb.Ruler.Exponent = floor(log10(max(clim_max)));
    cb.Ruler.TickLabelFormat = '%.1f';
    cb.Layout.Tile = 'east';
    cb.Ticks = linspace(clim_max * 0.1, clim_max * 0.9, 5);
end
