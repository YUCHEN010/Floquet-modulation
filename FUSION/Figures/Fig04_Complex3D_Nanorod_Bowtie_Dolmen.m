% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% SCRIPT:   Fig04_Complex3D_Nanorod_Bowtie_Dolmen.m   [Manuscript Fig. 4]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Reproduces Manuscript Fig. 4: Three complex 3D time-modulated plasmonic
%   nanoresonators (Gold Nanorod, Bowtie Antenna, Dolmen Resonator) under
%   Mp = 0.02, Omega = 0.05e15 rad/s, all solved via FUSION v3.0 Causal
%   Dual-LD PML QNM bases + negative-frequency conjugate twins.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function fig = Fig04_Complex3D_Nanorod_Bowtie_Dolmen(outDir)
    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    if isempty(which('Fmatrix')), run(fullfile(fusionRoot, 'init_FUSION.m')); end
    if nargin < 1 || isempty(outDir), outDir = fullfile(fusionRoot, 'Output_Figures'); end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n=== [Fig. 4] Complex 3D Geometries: Nanorod, Bowtie, Dolmen (Mp=0.02, Omega=0.05e15) ===\n');

    Params.Mp           = 0.02;
    Params.Omega        = 0.05e15;
    Params.n_floquet    = 20;
    Params.include_conj = true;
    Params.exact_conv   = true;

    models = {'NanorodF', 'BowtieF', 'DolmenF'};
    results = cell(1, 3);
    for s = 1:3
        results{s} = solve_floquet_3d_model(models{s}, Params);
        fprintf('  [%d/3] %s (%d conjugate-paired QNMs) solved in %.2f s\n', ...
            s, models{s}, results{s}.n_total_modes, results{s}.time_floquet);
    end

    fig = figure('Name', 'Fig. 4: Complex 3D Nanorod, Bowtie, Dolmen', 'Color', 'w', ...
        'Visible', 'off', 'MenuBar', 'none', 'ToolBar', 'none');
    fig.Position = [60, 40, 1260, 880];
    fontName = 'Arial'; fontSize = 13;

    col_pos = [ ...
        0.020, 0.01, 0.330, 0.75; ...
        0.350, 0.01, 0.315, 0.75; ...
        0.670, 0.01, 0.315, 0.75  ...
    ];

    ax_tops = gobjects(1, 3);
    for s = 1:3
        r = results{s};
        p_col = uipanel('Parent', fig, 'Position', col_pos(s,:), ...
            'BackgroundColor', 'w', 'BorderType', 'none');
        t_col = tiledlayout(p_col, 6, 1, 'TileSpacing', 'none', 'Padding', 'loose');

        opts = struct('fontName', fontName, 'fontSize', fontSize, 'xmin', r.xmin, 'xmax', r.xmax, ...
            'x_ticks', r.x_ticks, 'nfactor', r.nfactor, 'omegav', r.Comp.omegav, ...
            'f_real', r.f_real, 'f_imag', r.f_imag, 'Original_Omegas', r.Original_Omegas, ...
            'im_cap', r.im_cap, 'sigma_theory', {r.sigma_theory}, 'sigma_ref', [], ...
            'show_ylabel', (s == 1), 'label_x_offset', -0.11);
        ax_tops(s) = plot_floquet_panel_stack(t_col, opts);
    end

    % Measure exact figure-relative pixel boxes of the 3 plot columns so the
    % top schematics (a)-(c) and their labels align vertically with (d)-(f)
    drawnow;
    boxes = zeros(3, 4);
    for s = 1:3
        boxes(s, :) = getpixelposition(ax_tops(s), true);
    end
    top_axes_y = max(boxes(:, 2) + boxes(:, 4));
    fig_h      = fig.Position(4);
    img_bottom = top_axes_y + 42;
    img_h      = max(120, fig_h - img_bottom - 26);

    ax_imgs = gobjects(1, 3);
    for s = 1:3
        r = results{s};
        box_s = boxes(s, :);
        ax_img = axes('Parent', fig, 'Units', 'pixels', ...
            'Position', [box_s(1), img_bottom, box_s(3), img_h], ...
            'Color', 'w', 'Visible', 'off');
        ax_imgs(s) = ax_img;
        if exist(r.imgFile, 'file')
            im = imread(r.imgFile);
            % Auto-crop excess white canvas margins so all 3 schematics align
            mask = any(im < 248, 3);
            [rr_idx, cc_idx] = find(mask);
            if ~isempty(rr_idx)
                pad = 6;
                r1 = max(1, min(rr_idx) - pad); r2 = min(size(im, 1), max(rr_idx) + pad);
                c1 = max(1, min(cc_idx) - pad); c2 = min(size(im, 2), max(cc_idx) + pad);
                im = im(r1:r2, c1:c2, :);
            end
            image(ax_img, im);
            set(ax_img, 'YDir', 'reverse', 'Visible', 'off', ...
                'DataAspectRatio', [1 1 1], 'PlotBoxAspectRatioMode', 'auto');
            H_im = size(im, 1); W_im = size(im, 2);
            W_ax = box_s(3);    H_ax = img_h;
            sc = min(W_ax / W_im, H_ax / H_im) * 0.84;
            spanX = W_ax / sc; spanY = H_ax / sc;
            xlim(ax_img, (1 + W_im)/2 + [-spanX/2, spanX/2]);
            ylim(ax_img, (1 + H_im)/2 + [-spanY/2, spanY/2]);
        end
    end

    add_panel_labels(fig, { ...
        ax_imgs(1), '(a)', -48, +4,  +1, -1; ...
        ax_imgs(2), '(b)', -30, +4,  +2, +1; ...
        ax_imgs(3), '(c)', -30, +4,  +3, +1; ...
        ax_tops(1), '(d)', -48, +24, -1, -2; ...
        ax_tops(2), '(e)', -30, +24, -2, +2; ...
        ax_tops(3), '(f)', -30, +24, -3, +2  ...
    }, 18);

    export_fusion_figure(fig, fullfile(outDir, 'Fig04_Complex3D_Nanorod_Bowtie_Dolmen'));
    fprintf('  Saved Fig04_Complex3D_Nanorod_Bowtie_Dolmen (.png/.pdf)\n');
end
