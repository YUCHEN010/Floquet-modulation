% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% SCRIPT:   Fig11_StaticVal_Dolmen.m   [Manuscript Fig. 11 / Appendix F]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Reproduces Manuscript Fig. 11: Static validation (Mp = 0) of FUSION v3.0
%   (Causal Dual-LD PML QNM basis + conjugate twins) for the plasmonic
%   dolmen resonator against full-wave COMSOL FEM (DolmenCOMSOL.mat).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function fig = Fig11_StaticVal_Dolmen(outDir)
    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    if isempty(which('Fmatrix')), run(fullfile(fusionRoot, 'init_FUSION.m')); end
    if nargin < 1 || isempty(outDir), outDir = fullfile(fusionRoot, 'Output_Figures'); end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n=== [Fig. 11] Static Validation (Mp=0): Dolmen Resonator vs COMSOL ===\n');

    Params.Mp              = 0;
    Params.Omega           = 0.05e15;
    Params.n_floquet       = 8;
    Params.include_conj    = true;
    Params.exact_conv      = true;
    Params.need_static_ref = true;

    res = solve_floquet_3d_model('DolmenF', Params);

    ED = res.COMSOL_ref;
    if ~isempty(ED)
        w_r = ED(1,:) ./ res.nfactor;
        s_r = ED(2,:) ./ res.as;
        sigma_ref = { [w_r; 0*s_r], [w_r; 0*s_r], [w_r; s_r], [w_r; 0*s_r], [w_r; 0*s_r] };
    else
        sigma_ref = {};
    end

    fig = figure('Name', 'Fig. 11: Static Validation Dolmen', 'Color', 'w', ...
        'Visible', 'off', 'MenuBar', 'none', 'ToolBar', 'none');
    fig.Position = [100, 100, 1100, 950];
    fontName = 'Arial'; fontSize = 15;

    p_left  = uipanel('Parent', fig, 'Position', [0, 0, 0.40, 0.95], 'BackgroundColor', 'w', 'BorderType', 'none');
    p_right = uipanel('Parent', fig, 'Position', [0.40, 0, 0.60, 0.95], 'BackgroundColor', 'w', 'BorderType', 'none');

    t_left = tiledlayout(p_left, 4, 1, 'TileSpacing', 'compact', 'Padding', 'loose');
    ax_png = nexttile(t_left, 1);
    if exist(res.imgFile, 'file')
        image(ax_png, imread(res.imgFile)); axis(ax_png, 'image');
    end
    set(ax_png, 'Visible', 'off');
    ax_maps = plot_cached_mode_maps(res.FieldMap, res.n_map_modes, t_left, fontName, fontSize, 0.9);

    t_right = tiledlayout(p_right, 6, 1, 'TileSpacing', 'none', 'Padding', 'loose');
    opts = struct('fontName', fontName, 'fontSize', fontSize, 'xmin', res.xmin, 'xmax', res.xmax, ...
        'x_ticks', res.x_ticks, 'nfactor', res.nfactor, 'omegav', res.Comp.omegav, ...
        'f_real', res.f_real, 'f_imag', res.f_imag, 'Original_Omegas', res.Original_Omegas, ...
        'im_cap', res.im_cap, 'sigma_theory', {res.sigma_theory}, 'sigma_ref', {sigma_ref}, ...
        'theory_label', 'Floquet-QNM', 'ref_label', 'COMSOL');
    ax_top = plot_floquet_panel_stack(t_right, opts);
    t_right.Padding = 'loose';

    add_panel_labels(fig, { ...
        ax_png,     '(a)', -74, +20, +1, +1; ...
        ax_maps(1), '(b)', -74, +12, -1,  0; ...
        ax_maps(2), '(c)', -74, +12, +1,  0; ...
        ax_maps(3), '(d)', -74, +12, +1,  0; ...
        ax_top,     '(e)', -62, +26,  0, -1  ...
    }, 16);

    export_fusion_figure(fig, fullfile(outDir, 'Fig11_StaticVal_Dolmen'));
    fprintf('  Saved Fig11_StaticVal_Dolmen (.png/.pdf) in %.2f s\n', res.time_floquet);
end
