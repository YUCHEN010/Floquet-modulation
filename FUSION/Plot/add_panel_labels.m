% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   add_panel_labels.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Places crisp publication-grade APS/PRE panel labels — (a), (b), (c), ...
%   in Times New Roman — directly on each target axes in exact figure-pixel
%   coordinates with Clipping = 'off' and Visible = 'on', guaranteeing
%   visibility above uipanel backgrounds, identical rendering in exportapp
%   and exportgraphics, and mathematically exact 0.0-px column & row alignment.
%
% USAGE:
%   add_panel_labels(fig, items, fontSize)
%   items is N-by-4: {ax, lbl, dx_px, dy_px}
%         or N-by-6: {ax, lbl, dx_px, dy_px, colSpec, rowSpec}
%   where:
%     dx_px, dy_px : tentative offset from top-left corner of ax
%     colSpec      : 0 (no column snap), +g (snap to column group g),
%                    -g (designate this item as the X-anchor for column g)
%     rowSpec      : 0 (no row snap), +r (snap to row group r),
%                    -r (designate this item as the Y-anchor for row r)
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function add_panel_labels(fig, items, fontSize)
    if nargin < 3 || isempty(fontSize), fontSize = 22; end
    drawnow;

    n = size(items, 1);
    hasGroups = (size(items, 2) >= 6);

    P_fig  = zeros(n, 4);
    X_fig  = zeros(n, 1);
    Y_fig  = zeros(n, 1);
    colSp  = zeros(n, 1);
    rowSp  = zeros(n, 1);

    for k = 1:n
        ax = items{k, 1};
        dx = items{k, 3};
        dy = items{k, 4};
        P_fig(k, :) = getpixelposition(ax, true); % figure-relative pixels!
        X_fig(k)    = P_fig(k, 1) + dx;
        Y_fig(k)    = P_fig(k, 2) + P_fig(k, 4) + dy;
        if hasGroups
            colSp(k) = items{k, 5};
            rowSp(k) = items{k, 6};
        end
    end

    % Enforce exact 0.0-px column alignment
    if hasGroups
        cGroups = unique(abs(colSp(colSp ~= 0)));
        for g = cGroups(:)'
            idx = find(abs(colSp) == g);
            anc = find(colSp == -g, 1, 'first');
            if ~isempty(anc)
                X_target = X_fig(anc);
            else
                X_target = min(X_fig(idx));
            end
            X_fig(idx) = max(8, X_target);
        end

        % Enforce exact 0.0-px row alignment
        rGroups = unique(abs(rowSp(rowSp ~= 0)));
        for r = rGroups(:)'
            idx = find(abs(rowSp) == r);
            anc = find(rowSp == -r, 1, 'first');
            if ~isempty(anc)
                Y_target = Y_fig(anc);
            else
                Y_target = max(Y_fig(idx));
            end
            Y_fig(idx) = Y_target;
        end
    end

    for k = 1:n
        ax  = items{k, 1};
        lbl = items{k, 2};
        x_local = X_fig(k) - P_fig(k, 1);
        y_local = Y_fig(k) - P_fig(k, 2);
        text(ax, x_local, y_local, lbl, ...
            'Units', 'pixels', ...
            'FontName', 'Times New Roman', 'FontSize', fontSize, ...
            'FontWeight', 'normal', 'Color', [0 0 0], ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
            'Interpreter', 'none', 'Clipping', 'off', 'Visible', 'on');
    end
end
