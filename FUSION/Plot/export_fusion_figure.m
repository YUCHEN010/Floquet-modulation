% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   export_fusion_figure.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Flattens any uipanel containers onto the root figure at exact figure-
%   relative pixel coordinates (preserving 0.0-px alignment of all axes,
%   colorbars, legends, and panel labels) so MATLAB can export TRUE VECTOR
%   PDFs (infinite-zoom vector fonts, axes, and curves) alongside 400-DPI
%   high-resolution PNGs — completely eliminating exportapp raster blur.
%
% USAGE:
%   export_fusion_figure(fig, basePath)
%   writes [basePath '.pdf'] (vector) and [basePath '.png'] (400 DPI).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function export_fusion_figure(fig, basePath)
    drawnow; pause(0.15);

    % Flatten uipanels onto root figure while keeping exact pixel positions
    panels = findall(fig, 'Type', 'uipanel');
    if ~isempty(panels)
        axAll = findall(fig, 'Type', 'axes');
        cbAll = findall(fig, 'Type', 'colorbar');
        lgAll = findall(fig, 'Type', 'legend');
        objs  = [axAll; cbAll; lgAll];
        posF  = zeros(numel(objs), 4);
        for k = 1:numel(objs)
            posF(k, :) = getpixelposition(objs(k), true);
        end
        for k = 1:numel(objs)
            objs(k).Parent   = fig;
            objs(k).Units    = 'pixels';
            objs(k).Position = posF(k, :);
        end
        delete(panels);
        drawnow;
    end

    wState = warning('off', 'MATLAB:print:ContentTypeImageSuggested');
    cObj   = onCleanup(@() warning(wState)); %#ok<NASGU>
    exportgraphics(fig, [basePath '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(fig, [basePath '.png'], 'Resolution', 400, 'BackgroundColor', 'white');

    % Pop up finished figure window in interactive MATLAB desktop sessions
    if usejava('desktop')
        set(fig, 'MenuBar', 'figure', 'ToolBar', 'auto', 'Visible', 'on');
        figure(fig);
        drawnow;
    end
end
