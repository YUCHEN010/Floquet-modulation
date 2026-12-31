% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% SCRIPT:   Fig08_StaticVal_Sphere.m   [Manuscript Fig. 8 / Appendix F]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Reproduces Manuscript Fig. 8: Static validation (Mp = 0) of FUSION v3.0
%   (Causal Dual-LD PML QNM basis + conjugate twins) for the silver sphere
%   against exact analytical Mie theory.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function fig = Fig08_StaticVal_Sphere(outDir)
    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    if isempty(which('Fmatrix')), run(fullfile(fusionRoot, 'init_FUSION.m')); end
    if nargin < 1 || isempty(outDir), outDir = fullfile(fusionRoot, 'Output_Figures'); end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n=== [Fig. 8] Static Validation (Mp=0): Silver Sphere vs Exact Mie ===\n');

    Params.Mp           = 0;
    Params.Omega        = 0.05e15;
    Params.n_floquet    = 8;
    Params.include_conj = true;
    Params.exact_conv   = true;

    res = solve_floquet_3d_model('SphereF', Params);

    w_n = res.Comp.omegav / res.nfactor;
    mask = (w_n >= res.xmin) & (w_n <= res.xmax);
    sig_mie = Floquet_Mie_Sphere_Exact(res.Comp.omegav(mask), res.nfactor, res.Mat.gamma, ...
        res.Mat.eps_inf, res.r0, Params.Omega, 0, 5, 4);
    sigma_ref = cell(1, 5);
    for b = 1:5
        sigma_ref{b} = [w_n(mask); sig_mie(b, :)];
    end
    e0 = 100 * norm(res.sigma_theory{3}(mask) - sig_mie(3,:)) / max(norm(sig_mie(3,:)), eps);
    fprintf('  Static n=0 L2 error vs Exact Mie: %.2f%%\n', e0);

    fig = figure('Name', 'Fig. 8: Static Validation Sphere', 'Color', 'w', ...
        'Visible', 'off', 'MenuBar', 'none', 'ToolBar', 'none');
    fig.Position = [100, 100, 1100, 950];
    fontName = 'Arial'; fontSize = 15;

    p_left  = uipanel('Parent', fig, 'Position', [0, 0, 0.40, 0.95], 'BackgroundColor', 'w', 'BorderType', 'none');
    p_right = uipanel('Parent', fig, 'Position', [0.40, 0, 0.60, 0.95], 'BackgroundColor', 'w', 'BorderType', 'none');

    t_left = tiledlayout(p_left, 3, 1, 'TileSpacing', 'compact', 'Padding', 'loose');
    ax_png = nexttile(t_left, 1);
    if exist(res.imgFile, 'file')
        image(ax_png, imread(res.imgFile)); axis(ax_png, 'image');
    end
    set(ax_png, 'Visible', 'off');
    ax_maps = plot_cached_mode_maps(res.FieldMap, 2, t_left, fontName, fontSize, 0.8);

    t_right = tiledlayout(p_right, 6, 1, 'TileSpacing', 'none', 'Padding', 'loose');
    opts = struct('fontName', fontName, 'fontSize', fontSize, 'xmin', res.xmin, 'xmax', res.xmax, ...
        'x_ticks', res.x_ticks, 'nfactor', res.nfactor, 'omegav', res.Comp.omegav, ...
        'f_real', res.f_real, 'f_imag', res.f_imag, 'Original_Omegas', res.Original_Omegas, ...
        'im_cap', res.im_cap, 'sigma_theory', {res.sigma_theory}, 'sigma_ref', {sigma_ref}, ...
        'theory_label', 'Floquet-QNM', 'ref_label', 'Floquet-Mie');
    ax_top = plot_floquet_panel_stack(t_right, opts);
    t_right.Padding = 'loose';

    add_panel_labels(fig, { ...
        ax_png,     '(a)', -40, +20, +1, +1; ...
        ax_maps(1), '(b)', -66, +12, -1,  0; ...
        ax_maps(2), '(c)', -66, +12, +1,  0; ...
        ax_top,     '(d)', -62, +26,  0, -1  ...
    }, 16);

    export_fusion_figure(fig, fullfile(outDir, 'Fig08_StaticVal_Sphere'));
    fprintf('  Saved Fig08_StaticVal_Sphere (.png/.pdf) in %.2f s\n', res.time_floquet);
end
