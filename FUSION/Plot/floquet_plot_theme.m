% =========================================================================
% PROJECT:  FLOQUET MODULATION  (Unified Publication Plotting Theme)
% MODULE:   floquet_plot_theme.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Centralizes the exact publication visual style of Floquet modulation
%   (matching Fig2.m / SFig2.m / plot_vertical_XZ_modes.m / apply_custom_style.m)
%   so all manuscript figures and new examples share identical typography,
%   color palette, Red-White-Blue field colormap, and shared axis scaling.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU GPL v3.0
% =========================================================================

%% >>>>>>>>>>>>>>>>>>>>>>>> [NEW MODULE: Unified Floquet Modulation Plot Theme] >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
%  [HIGHLIGHT - YELLOW SECTION IN MATLAB EDITOR]
function T = floquet_plot_theme()
    % Typography (exact match to Fig2.m / SFig2.m)
    T.fontName       = 'Arial';
    T.fontSize       = 15;
    T.fontSizeSmall  = 12;
    T.lineWidthMain  = 1.8;
    T.lineWidthRef   = 1.2;
    T.boxLineWidth   = 1.0;

    % Signature Color Palette (exact match to Fig2.m / SFig2.m)
    T.c_qnm          = [0.00, 0.45, 0.74]; % Blue solid  : Floquet-QNM
    T.c_ref          = [0.85, 0.33, 0.10]; % Orange dash : Benchmark (Floquet-Mie / COMSOL / Paper)
    T.c_alt          = [0.15, 0.62, 0.28]; % Green       : Secondary / Baseline curve
    T.c_gray         = [0.50, 0.50, 0.50]; % Gray        : Reference / Envelope
    T.c_highlight    = [0.91, 0.96, 1.00]; % Soft blue   : Pulse / active window shading

    % Signature Red-White-Blue Field Colormap (exact match to plot_vertical_XZ_modes.m)
    color_nodes = [  5,  48,  97;
                    33, 102, 172;
                    67, 147, 195;
                   146, 197, 222;
                   247, 247, 247;
                   244, 165, 130;
                   214,  96,  77;
                   178,  24,  43;
                   103,   0,  31] / 255;
    T.cmap_field = interp1(linspace(0, 1, size(color_nodes, 1)), color_nodes, linspace(0, 1, 256)', 'pchip');

    % Shared per-panel power-of-10 scaling helper (fixes independent scaling bug!)
    T.compute_shared_scale = @compute_shared_scale_local;
    T.style_axis           = @style_axis_local;
end

function [scale_factor, exponent] = compute_shared_scale_local(varargin)
    max_val = 0;
    for k = 1:numel(varargin)
        v = varargin{k};
        if ~isempty(v)
            max_val = max(max_val, max(abs(v(:))));
        end
    end
    if max_val > 0 && (max_val < 1 || max_val >= 10)
        exponent     = floor(log10(max_val));
        scale_factor = 10^exponent;
    else
        exponent     = 0;
        scale_factor = 1;
    end
end

function style_axis_local(ax, T, x_ticks, xmin, xmax)
    set(ax, 'FontSize', T.fontSize, 'FontName', T.fontName, ...
        'LineWidth', T.boxLineWidth, 'TickLabelInterpreter', 'tex', ...
        'Box', 'on', 'TickDir', 'in');
    grid(ax, 'off');
    ax.YAxis.Exponent = 0;
    try ax.YAxis.ExponentLabelsVisible = 'off'; catch, end
    if nargin >= 5 && ~isempty(xmin) && ~isempty(xmax)
        xlim(ax, [xmin, xmax]);
    end
    if nargin >= 3 && ~isempty(x_ticks)
        xticks(ax, x_ticks);
    end
end
%% <<<<<<<<<<<<<<<<<<<<<<<< [END NEW MODULE] <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
