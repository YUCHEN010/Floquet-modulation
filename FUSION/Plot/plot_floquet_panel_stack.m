% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   plot_floquet_panel_stack.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Unified publication-quality 6-panel stack plotter for FUSION:
%     Panel 1   : Floquet quasienergy eigenvalues vs Static QNMs
%                 (properly filters positive-frequency window [xmin, xmax]
%                  when negative-frequency conjugate twins are enabled!)
%     Panels 2-6: Normalized harmonic scattering cross sections
%                 sigma_{sca, -2 ... +2} with ONE SHARED per-panel
%                 power-of-10 scale factor between theory and reference.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function ax1 = plot_floquet_panel_stack(t_right, opts)
    fontName       = opts.fontName;
    fontSize       = opts.fontSize;
    c_theory       = [0.85, 0.33, 0.10];
    c_static       = [0.00, 0.45, 0.74];
    label_x_offset = -0.10;
    if isfield(opts, 'label_x_offset'), label_x_offset = opts.label_x_offset; end

    xmin    = opts.xmin;
    xmax    = opts.xmax;
    x_ticks = opts.x_ticks;
    nfactor = opts.nfactor;
    w_n     = opts.omegav ./ nfactor;
    show_ylabel = ~isfield(opts, 'show_ylabel') || opts.show_ylabel;

    y_tag  = {'\omega-2\Omega', '\omega-\Omega', '\omega', '\omega+\Omega', '\omega+2\Omega'};
    y_tags = {'-2', '-1', '0', '+1', '+2'};

    % =====================================================================
    % Panel 1: Complex Eigenfrequencies (Positive-Frequency Window Filter)
    % =====================================================================
    ax1 = nexttile(t_right); hold(ax1, 'on'); grid(ax1, 'off'); box(ax1, 'on');

    fr_n = opts.f_real ./ nfactor;
    fi_n = opts.f_imag ./ nfactor;
    orig_w = opts.Original_Omegas;
    orig_w = orig_w(real(orig_w) > 0); % Plot positive static QNMs in positive window

    im_cap = Inf;
    if isfield(opts, 'im_cap') && ~isempty(opts.im_cap)
        im_cap = opts.im_cap;
    end

    % Filter Floquet eigenvalues within [xmin, xmax] and Im >= 0 (excludes negative twins & broad PML)
    vis_f = (fr_n >= xmin) & (fr_n <= xmax) & (fi_n >= -1e-6) & (fi_n <= im_cap);
    if ~any(vis_f)
        vis_f = (fr_n > 0) & (fi_n >= 0) & (fi_n <= im_cap);
    end
    y_vals_vis = [fi_n(vis_f); imag(orig_w)./nfactor];
    max_y_val  = max(abs(y_vals_vis));

    if max_y_val > 0 && (max_y_val < 1 || max_y_val > 10)
        exponent1     = floor(log10(max_y_val));
        scale_factor1 = 10^exponent1;
    else
        exponent1     = 0;
        scale_factor1 = 1;
    end

    plot(ax1, fr_n(vis_f), fi_n(vis_f) ./ scale_factor1, 'o', ...
        'MarkerSize', 4, 'MarkerEdgeColor', c_theory, 'LineWidth', 0.6);
    plot(ax1, real(orig_w)./nfactor, (imag(orig_w)./nfactor) ./ scale_factor1, 's', ...
        'MarkerSize', 10, 'LineWidth', 1.5, 'MarkerEdgeColor', c_static);

    set(ax1, 'XTickLabel', []);
    if show_ylabel
        ylabel(ax1, 'Im[\omega/\omega_{p}]', 'Units', 'normalized', 'Position', [label_x_offset, 0.5, 0]);
    end
    apply_custom_style(ax1, fontSize, fontName, x_ticks, xmin, xmax);

    y_top_raw = max(y_vals_vis) / scale_factor1;
    y_top = ceil(y_top_raw * 10) / 10;
    if y_top <= 0, y_top = 1; end
    if y_top >= 2, y_top = ceil(y_top); end
    y_ticks_1 = round(linspace(0, y_top, 3), 1);
    yticks(ax1, y_ticks_1);
    ylim(ax1, [-y_ticks_1(3)*0.12, y_ticks_1(3)*1.18]);

    if exponent1 ~= 0
        text(ax1, 0.015, 0.20, sprintf('\\times-10^{%d}', exponent1), 'Units', 'normalized', ...
            'FontSize', fontSize, 'FontName', fontName, 'VerticalAlignment', 'middle');
    end
    lg1 = legend(ax1, 'Floquet', 'Static', 'Location', 'northeast');
    set(lg1, 'Box', 'off', 'FontName', fontName, 'FontSize', max(fontSize-2, 10));

    % =====================================================================
    % Panels 2-6: Harmonic Scattering Cross Sections (Shared Y-Scale!)
    % =====================================================================
    has_ref = isfield(opts, 'sigma_ref') && ~isempty(opts.sigma_ref);
    ref_label = 'Reference';
    if isfield(opts, 'ref_label') && ~isempty(opts.ref_label), ref_label = opts.ref_label; end
    theory_label = 'Floquet-QNM';
    if isfield(opts, 'theory_label') && ~isempty(opts.theory_label), theory_label = opts.theory_label; end

    mask_x = (w_n >= xmin) & (w_n <= xmax);

    for i = 1:5
        ax = nexttile(t_right); hold(ax, 'on'); grid(ax, 'off'); box(ax, 'on');

        data = real(opts.sigma_theory{i});
        max_th = max(abs(data(mask_x)));
        max_rf = 0;
        if has_ref && ~isempty(opts.sigma_ref{i})
            x_ref = opts.sigma_ref{i}(1, :);
            d_ref = real(opts.sigma_ref{i}(2, :));
            mr = (x_ref >= xmin) & (x_ref <= xmax);
            if any(mr), max_rf = max(abs(d_ref(mr))); else, max_rf = max(abs(d_ref)); end
        end

        % ONE SHARED scale_factor per panel so theory and reference are always on identical scale!
        max_val = max(max_th, max_rf);
        if max_val > 1e-12
            exponent     = floor(log10(max_val));
            scale_factor = 10^exponent;
        else
            exponent     = 0;
            scale_factor = 1;
        end

        plot_data = data / scale_factor;
        plot(ax, w_n, plot_data, 'Color', c_static, 'LineWidth', 1.8);

        if has_ref && ~isempty(opts.sigma_ref{i})
            plot_data2 = d_ref / scale_factor;
            plot(ax, x_ref, plot_data2, '--', 'Color', c_theory, 'LineWidth', 1.2);
        end

        if show_ylabel
            ylabel(ax, ['\sigma_{sca,', y_tags{i}, '}'], 'Units', 'normalized', 'Position', [label_x_offset, 0.5, 0]);
        end

        if max_val > 1e-12
            y_hi = max(max_th, max_rf) / scale_factor;
            y_hi_r = ceil(y_hi * 10) / 10;
            if y_hi_r <= 0, y_hi_r = 1.0; end
            y_ticks = round(linspace(0, y_hi_r, 3), 1);
            if y_ticks(3) == 0, y_ticks = [0, 0.5, 1.0]; end
            yticks(ax, y_ticks);
            ylim(ax, [-y_ticks(3)*0.10, y_ticks(3)*1.15]);
        else
            yticks(ax, [0, 0.5, 1.0]);
            ylim(ax, [-0.10, 1.15]);
        end

        apply_custom_style(ax, fontSize, fontName, x_ticks, xmin, xmax);

        if exponent ~= 0 && max_val > 1e-12
            text(ax, 0.015, 0.20, sprintf('\\times10^{%d}', exponent), 'Units', 'normalized', ...
                'FontSize', fontSize, 'FontName', fontName, 'VerticalAlignment', 'middle');
        end
        if i < 5
            set(ax, 'XTickLabel', []);
        else
            xlabel(ax, '\omega/\omega_{p}', 'FontName', fontName, 'FontSize', fontSize);
        end
        text(ax, 0.89, 0.20, y_tag{i}, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
            'FontName', fontName, 'FontSize', fontSize);

        if i == 1
            if has_ref
                lg = legend(ax, {theory_label, ref_label}, 'Location', 'northeast');
            else
                lg = legend(ax, {theory_label}, 'Location', 'northeast');
            end
            set(lg, 'Box', 'off', 'FontName', fontName, 'FontSize', max(fontSize-2, 10));
        end
    end
end
