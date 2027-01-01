% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Ptitcyn et al. LPR 2023 Fig. 5e)
% MODULE:   run_benchmark_Ptitcyn_LPR2023_Fig5e.m
% -------------------------------------------------------------------------
% REFERENCE:
%   G. Ptitcyn, A. Lamprianidis, T. Karamanos, V. Asadchy, R. Alaee,
%   M. Muller, M. Albooyeh, M. S. Mirmoosa, S. Fan, S. Tretyakov, and
%   C. Rockstuhl, "Floquet-Mie Theory for Time-Varying Dispersive Spheres",
%   Laser & Photonics Reviews 17, 2100683 (2023), Fig. 5(e).
%   DOI: https://doi.org/10.1002/lpor.202100683
%
% DESCRIPTION:
%   One-click benchmark driver reproducing Figure 5(e) ("Fast modulation,
%   strong dispersion") for a 3D time-varying dispersive Lorentz sphere
%   with modulated bulk electron density (plasma frequency squared):
%       omega_p^2(t) = omega_p0^2 * [1 + Ms * cos(omega_m * t)],   Ms = 0.9.
%
%   WORKFLOW PIPELINE:
%     Step 1 : Load (or extract via COMSOL axisymmetric m=1) 3D static QNM
%              basis (E, H, P, J) with exact negative conjugate twins.
%     Step 2 : Rank & select dominant broadband bright QNM twin pairs and
%              verify static (Ms = 0) 3D QNM + Green accuracy vs exact Mie.
%     Step 3 : Assemble sparse block-tridiagonal 3D Floquet Hamiltonian
%              (Fmatrix_3D_Lorentz.m) and compute time-domain external fields
%              via uniform frequency sampling -> exact Block-Thomas resolvent
%              -> 3D Free-Space Dyadic Green's Function -> Causal IDFT
%              (Calculate_Excitation_3D_Green_TD.m).
%     Step 4 : Compute exact analytical Lorentz Floquet-Mie reference
%              (Floquet_Mie_Lorentz_TD.m, Eqs. 8-30) and cross-check against
%              1200 DPI digitized paper waveforms.
%     Step 5 : Export publication-grade 2-panel stacked time-domain figure
%              in the unified Floquet modulation style (floquet_plot_theme.m).
%
% KEY PARAMETER DICTIONARY (Ptitcyn et al., LPR 2023, 17, 2100683, p. 13):
%   --- Lorentz Sphere Material & Geometry (returned in cfg) ---
%   cfg.omega_n     : [rad/s] Reference Lorentz resonance frequency (2*pi*100 THz;
%                             all equations are scale-invariant in units of omega_n).
%   cfg.eps_inf     : [1]     High-frequency background permittivity inside sphere (1.0).
%   cfg.omega0_L    : [rad/s] Lorentz oscillator resonance frequency (= omega_n).
%   cfg.gamma_L     : [rad/s] Lorentz damping rate (= omega_n / 120).
%   cfg.omegap_L    : [rad/s] Unmodulated plasma frequency (= sqrt(1.12) * omega_n).
%   cfg.R           : [m]     Sphere radius (= 1.824 * c0 / omega_n).
%   cfg.r_A, cfg.r_B: [m]     External observation points:
%                             A' = (0, 0, 2.432*c0/omega_n) for E_x^sca,
%                             B' = (2.432*c0/omega_n, 0, 0) for H_y^sca.
%
%   --- Broadband Gaussian Pulse Excitation (cfg) ---
%   cfg.E0          : [V/m]   Peak electric field amplitude (1.0 V/m, x-polarized, +z).
%   cfg.omega_inc   : [rad/s] Pulse carrier frequency (= 1.0 * omega_n, on-resonance).
%   cfg.T0          : [s]     Gaussian pulse duration (= 1.934 * 2*pi/omega_n).
%   cfg.t0          : [s]     Pulse arrival center time (= 8 * T0).
%
%   --- Floquet Modulation & Modal Selection ---
%   Params.Mp       : [1]     Modulation depth Ms (= 0.9; 19x swing in omega_p^2(t)).
%   Params.Omega    : [rad/s] Angular modulation frequency omega_m (= omega_n / 2).
%   Params.n_floquet: [int]   Floquet harmonic cutoff n in [-n_floquet..+n_floquet]
%                             (6 covers +/- 3*omega_n around carrier frequency).
%   N_keep_pos      : [int]   Number of bright positive-frequency QNMs retained (180);
%                             paired with 180 negative conjugate twins -> 360 total modes.
%   w_rank          : [rad/s] Broadband frequency grid [0.35, 1.85]*omega_n used to
%                             rank modal polarization (sP) & field (sE) strength.
%   forceRecompute  : [bool]  3rd arg to extract_3D_Sphere_Axisym_QNMs: false loads
%                             cached QNM_3D_Fig5e.mat (~0.5 s); true re-runs COMSOL (~1-2 min).
%
%   --- Uniform Frequency Sampling & IDFT Controls (SimCfg) ---
%   SimCfg.N_fft    : [int]   Number of FFT bins (2048 -> fine time sampling).
%   SimCfg.T_fft_T0 : [1]     Total IDFT period in units of T0 (35.0 T0 -> zero
%                             circular wrap-around aliasing over display window [5, 25] T0).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

%% >>>>>>>>>>>>>>>>>>>>>>>> [BENCHMARK: Ptitcyn et al. LPR 2023 (17:2100683) Fig. 5(e)] >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
%  [HIGHLIGHT - YELLOW SECTION IN MATLAB EDITOR]
clear;

%% Step 0: Initialize Toolbox Paths & Physical Constants (Scripts/ & Data/)
scriptDir = fileparts(mfilename('fullpath')); % Current Scripts/ subfolder
benchDir  = fileparts(scriptDir);             % Parent benchmark directory
dataDir   = fullfile(benchDir, 'Data');       % Data/ subfolder for .mat, .mph, .csv, and figures
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
floqRoot  = fileparts(fileparts(benchDir));   % FUSION standalone package root
addpath(floqRoot);
init_FUSION();                                % Register standalone FUSION v3.0 core & plot theme
addpath(scriptDir);

fprintf('=========================================================================\n');
fprintf('  Benchmark: Ptitcyn et al. LPR 2023 (17:2100683) Fig. 5(e)\n');
fprintf('=========================================================================\n');

% Load optional 1200 DPI digitized paper curves from Data/ for secondary cross-check
paperMat = fullfile(dataDir, 'paper_fig5ae_data.mat');
hasPaper = (exist(paperMat, 'file') == 2);
if hasPaper
    PData     = load(paperMat);
    PaperFig5 = PData.PaperFig5;
end

eps0 = 8.854187817e-12;  % Vacuum permittivity [F/m]
mu0  = 4 * pi * 1e-7;    % Vacuum permeability [H/m]
c0   = 1 / sqrt(eps0 * mu0); % Speed of light [m/s]

%% Step 1: Load (or Extract via COMSOL) 3D Static Lorentz Sphere QNMs (m = 1 Axisymmetric)
%  Set 3rd argument to true to re-extract from COMSOL (requires COMSOL Server on port 2036).
cn = 'Fig5e';
[QNM, cfg] = extract_3D_Sphere_Axisym_QNMs(cn, dataDir, false);

fprintf('\n=== Running 3D Floquet-QNM + 3D Green + IDFT for %s ===\n', cn);
if isfield(QNM, 'ortho_diag_err') && ~isnan(QNM.ortho_diag_err)
    fprintf('  Loaded %d static QNMs (%d pos + %d neg twins) | Full-domain (E,H,P,J) ortho: diag=%.2e, off=%.2e\n', ...
        numel(QNM.omega), QNM.n_pos, QNM.n_pos, QNM.ortho_diag_err, QNM.ortho_max_off);
else
    fprintf('  Loaded %d Dual-LD PML static QNMs (%d pos + %d neg twins)\n', ...
        numel(QNM.omega), QNM.n_pos, QNM.n_pos);
end

%% Step 2: Broadband Bright-Mode Selection & Static Analytical Mie Sanity Check
%  Scores every positive/negative QNM twin pair by its integrated polarization energy (sP)
%  and internal electric-field energy (sE) under x-polarized plane-wave excitation across
%  w_rank in [0.35, 1.85]*omega_n, retaining the top 180 conjugate twin pairs (360 modes).
n_pos      = QNM.n_pos;
w_vol      = reshape(QNM.mesh_vol, 1, []);            % [1 x N_pts] quarter-sphere volume weights [m^3]
w_rank     = linspace(0.35, 1.85, 50).' * cfg.omega_n;% Ranking frequency band [rad/s]
N_keep_pos = min(180, n_pos);                         % Retained positive modes (360 total with twins)

k_rank  = w_rank / c0;
Einc_rk = exp(-1i * (QNM.coord(3, :).' * k_rank.'));  % Incident plane wave exp(-i*k*z) [N_pts x 50]
Eint_rk = QNM.sym_factor * ((QNM.Ex .* w_vol) * Einc_rk);
a_rk    = (-eps0 * (QNM.omega .* (QNM.eps - cfg.eps_inf)) .* Eint_rk) ./ (w_rank.' - QNM.omega);

P_norm2 = QNM.sym_factor * ((abs(QNM.Px).^2 + abs(QNM.Py).^2 + abs(QNM.Pz).^2) * w_vol.');
E_norm2 = QNM.sym_factor * ((abs(QNM.Ex).^2 + abs(QNM.Ey).^2 + abs(QNM.Ez).^2) * w_vol.');
sP_all  = sum(abs(a_rk).^2, 2) .* P_norm2;
sE_all  = sum(abs(a_rk).^2, 2) .* E_norm2;
sP_pos  = sP_all(1:n_pos) + sP_all(n_pos + (1:n_pos)); % Combined (+alpha, -alpha) polarization score
sE_pos  = sE_all(1:n_pos) + sE_all(n_pos + (1:n_pos)); % Combined (+alpha, -alpha) field score
score   = sP_pos / (max(sP_pos) + 1e-300) + sE_pos / (max(sE_pos) + 1e-300);

[~, rank_pos]  = sort(score, 'descend');
keep_pos       = sort(rank_pos(1:N_keep_pos));
Target_Indices = [keep_pos; keep_pos + n_pos];        % Always preserve exact conjugate twin pairs!

% Static limit (Ms = 0) check: verify selected 360-mode basis matches full basis & exact Mie
sc      = QNM.static_check;
eps_fun = @(w) cfg.eps_inf * (1 - (cfg.omegap_L^2) ./ (w.^2 - cfg.omega0_L^2 - 1i * w * cfg.gamma_L));
[Ex_mie_cur, Hy_mie_cur] = analytical_static_Mie_3D(sc.w_test, cfg.R, eps_fun, cfg.r_A(3), cfg.r_B(1), 14);
k_t     = sc.w_test / c0;
Einc_t  = exp(-1i * (QNM.coord(3, :).' * k_t.'));
a_full  = (-eps0 * (QNM.omega .* (QNM.eps - cfg.eps_inf)) .* ...
    (QNM.sym_factor * ((QNM.Ex .* w_vol) * Einc_t))) ./ (sc.w_test.' - QNM.omega);
[Ex_full, Hy_full] = green3D_external_EH(QNM.coord, w_vol, ...
    QNM.Px.'*a_full, QNM.Py.'*a_full, QNM.Pz.'*a_full, k_t, cfg.r_A(3), cfg.r_B(1));
a_sub   = a_full(Target_Indices, :);
[Ex_sub, Hy_sub] = green3D_external_EH(QNM.coord, w_vol, ...
    QNM.Px(Target_Indices,:).'*a_sub, QNM.Py(Target_Indices,:).'*a_sub, QNM.Pz(Target_Indices,:).'*a_sub, ...
    k_t, cfg.r_A(3), cfg.r_B(1));
fprintf('  Selected %d bright modes (%d twin pairs) | Static Mie L2 err: Ex=%.2f%% (full %.2f%%), Hy=%.2f%% (full %.2f%%)\n', ...
    numel(Target_Indices), N_keep_pos, ...
    100*norm(Ex_sub-Ex_mie_cur)/norm(Ex_mie_cur), 100*norm(Ex_full-Ex_mie_cur)/norm(Ex_mie_cur), ...
    100*norm(Hy_sub-Hy_mie_cur)/norm(Hy_mie_cur), 100*norm(Hy_full-Hy_mie_cur)/norm(Hy_mie_cur));

%% Step 3: Build 3D Floquet-QNM Hamiltonian & Solve Broadband Time-Domain External Fields
Params = struct();
Params.Mp        = cfg.Ms;      % Plasma-frequency modulation depth Ms = 0.9
Params.Omega     = cfg.omega_m; % Fast modulation frequency omega_m = omega_n / 2
Params.n_floquet = 6;           % Floquet harmonic cutoff n = -6..+6 (covers +/- 3*omega_n)

SimCfg = struct();
SimCfg.N_fft    = 2048;         % Uniform FFT bins
SimCfg.T_fft_T0 = 35.0;         % Total time window [0, 35] T0 (zero aliasing on [5, 25] T0)

t_c = tic;
% Step 3a: Assemble sparse block-tridiagonal Floquet matrix HF (doEig = false -> use Block-Thomas!)
Floquet = Fmatrix_3D_Lorentz(QNM, Params, Target_Indices, false);
fprintf('  Floquet Hamiltonian (%dx%d sparse block-tridiag) built in %.2f s\n', ...
    Floquet.total_size, Floquet.total_size, toc(t_c));

% Step 3b: Uniform frequency solve (Block-Thomas) -> 3D Dyadic Green -> Causal IDFT
Res  = Calculate_Excitation_3D_Green_TD(QNM, Target_Indices, Floquet, Params, cfg, SimCfg);
dt_c = toc(t_c);
fprintf('  Fig5e Floquet-QNM completed in %.2f s total!\n', dt_c);

%% Step 4: Exact Analytical Lorentz Floquet-Mie Benchmark (Ptitcyn et al., Eqs. 8-30)
%  nn = 8 harmonic orders, nu_max = 12 spherical multipoles (fully converged in ~0.2 s)
t_m    = tic;
MieRes = Floquet_Mie_Lorentz_TD(cfg, SimCfg, 8, 12);
fprintf('  Fig5e Exact Analytical Floquet-Mie computed in %.2f s!\n', toc(t_m));

% Save full benchmark dataset
Results = struct();
Results.Fig5e.cfg     = cfg;
Results.Fig5e.Res     = Res;
Results.Fig5e.MieRes  = MieRes;
Results.Fig5e.runtime = dt_c;
Results.Fig5e.n_modes = numel(Target_Indices);
Results.Fig5e.nF      = Params.n_floquet;

save(fullfile(dataDir, 'FQNM_3D_Fig5e_Results.mat'), 'Results');

%% Step 5: Publication Figure — 2-Panel Stacked Time-Domain Benchmark (Unified Floquet Style)
%  Uses floquet_plot_theme.m: Arial 15pt, Blue solid Floquet-QNM vs Orange dashed Exact
%  Floquet-Mie (Ptitcyn et al., LPR 2023), soft blue 99%-pulse-energy shading, box on, grid off.
T = floquet_plot_theme();

fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100, 70, 760, 620], ...
    'Name', 'Benchmark: Ptitcyn et al. LPR 2023 (17:2100683) Fig. 5(e)');

tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'loose');

% Panel specifications: {paperKey, fieldKey, yLabel, title, yLims, yTicks, yScale, expTag}
panel_specs = { ...
    'Fig5e_E', 'Ex_A_t', 'E_x^{sca}(r_{A''}, t)', '', [-1.25, 1.25], [-1, 0, 1], 1,    ''; ...
    'Fig5e_H', 'Hy_B_t', 'H_y^{sca}(r_{B''}, t)', '', [-1.55, 1.55], [-1, 0, 1], 1e-3, '\times 10^{-3}' ...
};
x_ticks = [5, 10, 15, 20, 25];

fprintf('\n================ Benchmark Summary: 3D Floquet-QNM vs Exact Floquet-Mie (Ptitcyn LPR 2023 Fig. 5e) ================\n');
ax_list = gobjects(1, 2);
for p = 1:2
    pKey      = panel_specs{p, 1};
    fKey      = panel_specs{p, 2};
    ylab      = panel_specs{p, 3};
    col_title = panel_specs{p, 4};
    ylims     = panel_specs{p, 5};
    ytks      = panel_specs{p, 6};
    y_scale   = panel_specs{p, 7};
    exp_tag   = panel_specs{p, 8};

    tf    = Res.t_over_T0;
    y_qnm = Res.(fKey);
    y_mie = MieRes.(fKey);

    % Quantitative accuracy metrics over paper display window t/T0 in [5, 25]
    mask_t = (tf >= 5) & (tf <= 25);
    cc_m   = corrcoef(y_qnm(mask_t), y_mie(mask_t));
    corr_m = cc_m(1, 2);
    l2_m   = norm(y_qnm(mask_t) - y_mie(mask_t)) / norm(y_mie(mask_t));
    pk_m   = max(abs(y_mie(mask_t)));
    pk_q   = max(abs(y_qnm(mask_t)));

    paper_str = '';
    if hasPaper && isfield(PaperFig5, pKey)
        tp = PaperFig5.(pKey).t_over_T0;
        yp = PaperFig5.(pKey).val;
        cc_p = corrcoef(interp1(tf, y_qnm, tp, 'pchip'), yp);
        paper_str = sprintf(' | vs Digitized Paper r=%.4f', cc_p(1, 2));
    end
    fprintf('  %-7s | ExactMie pk=%.4e | FQNM pk=%.4e (%+.1f%%), r=%.4f, L2=%.2f%%%s\n', ...
        pKey, pk_m, pk_q, 100*(pk_q - pk_m)/pk_m, corr_m, 100*l2_m, paper_str);

    ax = nexttile(tl, p);
    ax_list(p) = ax;
    hold(ax, 'on');

    % Soft light-blue shading marking 99% incident Gaussian pulse temporal energy window
    patch(ax, [6.18, 9.82, 9.82, 6.18], [ylims(1), ylims(1), ylims(2), ylims(2)], ...
        T.c_highlight, 'EdgeColor', 'none', 'HandleVisibility', 'off');

    % Digitized published reference curve from Ptitcyn et al. (LPR 2023, Fig. 5e)
    if hasPaper && isfield(PaperFig5, pKey)
        tp = PaperFig5.(pKey).t_over_T0;
        yp = PaperFig5.(pKey).val;
        mask_p = (tp >= 5) & (tp <= 25);
        plot(ax, tp(mask_p), yp(mask_p) / y_scale, ':', 'Color', [0.30, 0.30, 0.30], ...
            'LineWidth', 1.35, 'DisplayName', 'Ptitcyn et al. (LPR 2023)');
    end

    % Primary curve: 3D Floquet-QNM + 3D Green (Signature Blue Solid)
    plot(ax, tf(mask_t), y_qnm(mask_t) / y_scale, '-', 'Color', T.c_qnm, ...
        'LineWidth', T.lineWidthMain, 'DisplayName', 'Floquet-QNM');

    % Reference curve: Exact Analytical Floquet-Mie (Signature Orange Dashed)
    plot(ax, tf(mask_t), y_mie(mask_t) / y_scale, '--', 'Color', T.c_ref, ...
        'LineWidth', T.lineWidthRef + 0.15, 'DisplayName', 'Floquet-Mie');
    hold(ax, 'off');

    T.style_axis(ax, T, x_ticks, 5, 25);
    ylim(ax, ylims);
    yticks(ax, ytks);
    ylabel(ax, ylab, 'FontName', T.fontName, 'FontSize', T.fontSize);

    if ~isempty(col_title)
        title(ax, col_title, 'FontName', T.fontName, 'FontSize', T.fontSize, 'FontWeight', 'normal');
    end
    if ~isempty(exp_tag)
        text(ax, 0.02, 0.90, exp_tag, 'Units', 'normalized', ...
            'FontSize', T.fontSizeSmall, 'FontName', T.fontName, 'Interpreter', 'tex', ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end

    if p == 1
        lg = legend(ax, 'Location', 'northeast');
        set(lg, 'FontSize', T.fontSizeSmall, 'FontName', T.fontName);
        legend(ax, 'boxoff');
        set(ax, 'XTickLabel', []);
    else
        xlabel(ax, 't / T_0', 'FontName', T.fontName, 'FontSize', T.fontSize);
    end
end

add_panel_labels(fig, { ...
    ax_list(1), '(a)', -74, +5, -1, 0; ...
    ax_list(2), '(b)', -74, +5, +1, 0  ...
}, 18);

outPng = fullfile(dataDir, 'Benchmark_Ptitcyn_LPR2023_Fig5e.png');
outPdf = fullfile(dataDir, 'Benchmark_Ptitcyn_LPR2023_Fig5e.pdf');
outFig = fullfile(dataDir, 'Benchmark_Ptitcyn_LPR2023_Fig5e.fig');
exportgraphics(fig, outPng, 'Resolution', 400);
exportgraphics(fig, outPdf, 'ContentType', 'vector');
savefig(fig, outFig);
if usejava('desktop')
    set(fig, 'Visible', 'on');
    figure(fig);
    drawnow;
end
fprintf('\nSaved Ptitcyn LPR 2023 Fig. 5(e) benchmark figures:\n  %s\n  %s\n', outPng, outPdf);
%% <<<<<<<<<<<<<<<<<<<<<<<< [END BENCHMARK: Ptitcyn et al. LPR 2023 Fig. 5(e)] <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
