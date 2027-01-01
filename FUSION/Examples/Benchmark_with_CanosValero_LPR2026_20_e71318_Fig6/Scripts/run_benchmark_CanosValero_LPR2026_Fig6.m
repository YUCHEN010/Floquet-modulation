% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Canos Valero et al. LPR 2026)
% MODULE:   run_benchmark_CanosValero_LPR2026_Fig6.m
% -------------------------------------------------------------------------
% REFERENCE:
%   A. Canos Valero, S. Gladyshev, D. Globosits, S. Rotter, E. A. Muljarov,
%   and T. Weiss, "Revealing the Resonant Physics of Open Photonic Time
%   Crystals", Laser & Photonics Reviews 20, e71318 (2026), Fig. 6(c).
%   DOI: https://doi.org/10.1002/lpor.71318
%
% DESCRIPTION:
%   One-click benchmark driver adapting the Floquet-QNM framework to a 2D
%   non-dispersive dielectric Open Photonic Time Crystal (Open-PTC) cavity
%   with periodically modulated permittivity:
%       eps(t) = eps_u + eps_mod * sin(Omega * t + phi_mod),   eps_u = 16.
%
%   WORKFLOW PIPELINE:
%     Step 1 : Load (or extract via COMSOL ewfd) complete broadband 2D static
%              QNM+PML basis with exact causal negative twins (-w_m*, E_m*)
%              and 6-point Dunavant Gauss quadrature inside the cavity.
%     Step 2 : Select active QNM+PML modes with significant cavity overlap.
%     Step 3 : Verify static single-frequency QNM + 2D Free-Space Green's
%              function external field against COMSOL ewfd at 424.23 THz.
%     Step 4 : Solve the exact divided-out 1/eps(t) chain-rule Floquet-QNM
%              Hamiltonian (Fmatrix_2D_Dielectric) and compute time-domain
%              external fields at r_probe via uniform Bromwich frequency
%              sampling + 2D Free-Space Green's function + causal IDFT
%              (Calculate_Excitation_2D_Green_TD) for eps = 0, 0.472, 1.0.
%     Step 5 : Export unified Floquet-style time-domain benchmark figure
%              (Benchmark_CanosValero_LPR2026_Fig6_TimeDomain.png/.pdf/.fig).
%     Step 6 : Export Floquet quasi-eigenfrequency trajectory showing the
%              parametric lasing transition across Im(f_F) = 0
%              (Benchmark_CanosValero_LPR2026_Fig6_Eigenvalues.png/.pdf).
%
% KEY PARAMETER DICTIONARY:
%   --- Physical & Geometry Parameters (Paper Fig. 6 / Table S1) ---
%   QNM.eps_u       : [1]     Unmodulated static cavity permittivity (16.0).
%   QNM.eps_b       : [1]     Surrounding background permittivity (1.0, air).
%   f0_THz          : [THz]   Incident plane-wave frequency (424.23 THz = Re[f_alpha]
%                             of the target Q ~ 68 cavity mode in Fig. 6b).
%   omega0          : [rad/s] Incident angular frequency 2*pi*f0_THz*1e12.
%   phi0            : [rad]   Initial phase of E_inc(x,t) = E0*cos(k0*x - omega0*t + phi0)
%                             (pi/2 matches COMSOL ewte background excitation).
%   r_probe         : [m]     [2x1] external probe coordinates (350, -47.503) nm,
%                             located 150 nm downstream of the rightmost cavity vertex.
%
%   --- Floquet Modulation Parameters (Params) ---
%   eps_list        : [1]     Modulation amplitudes eps_mod = [0, 0.472, 1.0]:
%                             0 = passive static; 0.472 = parametric threshold (Eq. 20);
%                             1.0 = above-threshold exponential lasing regime.
%   Params.Omega    : [rad/s] Parametric modulation frequency Omega = 2*omega0
%                             (hybrids target mode +alpha with m=-1 replica of -alpha).
%   Params.phi_mod  : [rad]   Modulation phase offset (pi matches COMSOL ewte phase).
%   Params.n_floquet: [int]   Floquet harmonic truncation n in [-n_floquet..+n_floquet]
%                             (2 for modulated cases; 1 for static eps = 0).
%
%   --- Uniform Frequency Sampling & Bromwich IDFT Parameters (SimCfg) ---
%   SimCfg.N_fft          : [int]   Number of uniform FFT bins (4096 -> dt = 0.0977 fs).
%   SimCfg.T_fft          : [s]     Total IDFT time window (400 fs >> 115 fs plot range,
%                                   preventing circular wrap-around aliasing).
%   SimCfg.f_band_max_THz : [THz]   Frequency cutoff for active bins (1800 THz, covers
%                                   all cavity QNMs and Floquet sidebands).
%   SimCfg.eta_min        : [rad/s] Minimum Bromwich contour shift Im(w) = eta > 0 for
%                                   clean causal turn-on at t = 0.
%   SimCfg.eta_margin     : [rad/s] Extra safety margin above max Im(omega_F) so the
%                                   contour stays strictly above unstable lasing poles
%                                   (essential when eps = 1.0 has Im(omega_F) > 0!).
%
%   --- Basis Selection & Caching ---
%   forceRecompute  : [bool]  2nd arg to extract_2D_OpenPTC_QNMs: false loads cached
%                             QNM_2D_cavity.mat (~0.1 s); true re-runs COMSOL (~1 min).
%   M_abs >= 1e-3   : [1]     Overlap threshold pruning pure zero-cavity-energy PML modes
%                             while keeping all physical cavity & radiative PML modes.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

%% >>>>>>>>>>>>>>>>>>>>>>>> [BENCHMARK: Canos Valero et al. LPR 2026 (20:e71318) Fig. 6] >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
%  [HIGHLIGHT - YELLOW SECTION IN MATLAB EDITOR]
clear;

%% Step 0: Initialize Toolbox & Resolve Directory Paths (Scripts/ & Data/)
scriptDir = fileparts(mfilename('fullpath')); % Current Scripts/ subfolder
benchDir  = fileparts(scriptDir);             % Parent benchmark directory
dataDir   = fullfile(benchDir, 'Data');       % Data/ subfolder for .mat, .mph, and figures
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
floqRoot  = fileparts(fileparts(benchDir));   % FUSION standalone package root
addpath(floqRoot);
init_FUSION();                                % Register standalone FUSION v3.0 core & plot theme
addpath(scriptDir);

fprintf('======================================================================\n');
fprintf('  Benchmark: Canos Valero et al. LPR 2026 (20:e71318) Fig. 6(c)\n');
fprintf('======================================================================\n');

%% Step 1: Load (or Extract via COMSOL) Broadband 2D Static QNM+PML Basis
%  Set 2nd argument to true to re-extract from COMSOL (requires COMSOL Server on port 2036).
QNM  = extract_2D_OpenPTC_QNMs(dataDir, false);
eps0 = 8.854187817e-12;  % Vacuum permittivity [F/m]
mu0  = 4 * pi * 1e-7;    % Vacuum permeability [H/m]
c0   = 1 / sqrt(eps0 * mu0); % Speed of light in vacuum [m/s]

fprintf('Loaded %d static QNMs (%d positive + %d negative twins + %d purely-imaginary).\n', ...
    numel(QNM.omega), QNM.n_pos, QNM.n_pos, QNM.n_imag);
if isfield(QNM, 'ortho_max_off')
    fprintf('Full-domain bi-orthonormality verified: max|G_ii - 1| = %.2e | max|G_ij (i~=j)| = %.2e\n', ...
        QNM.ortho_diag_err, QNM.ortho_max_off);
end

%% Step 2: Select Active Static QNM+PML Basis (Always Pairing + and - Conjugate Twins + Imag Modes)
%  M_abs(m) = eps0 * eps_u * int_{cav} |E_m|^2 dS measures each mode's energy inside the cavity.
%  Modes with M_abs < 3e-3 reside almost purely inside the PML and have negligible coupling.
if isfield(QNM, 'M_abs')
    m_thr    = 3e-3;
    sel_pos  = find(QNM.M_abs(1:QNM.n_pos) >= m_thr);
    sel_imag = [];
    if isfield(QNM, 'n_imag') && QNM.n_imag > 0
        sel_imag = find(QNM.M_abs(2*QNM.n_pos + (1:QNM.n_imag)) >= m_thr);
    end
    Target_Indices = [sel_pos; sel_pos + QNM.n_pos; 2*QNM.n_pos + sel_imag]; % Preserve (+,-) twins + imag
else
    Target_Indices = (1:numel(QNM.omega)).';
    sel_pos = (1:QNM.n_pos).'; sel_imag = [];
end
fprintf('Selected %d active QNM+PML modes (%d pos + %d neg twins + %d pure-imag) with M_abs >= 3e-3.\n', ...
    numel(Target_Indices), numel(sel_pos), numel(sel_pos), numel(sel_imag));

%% Step 3: Static Single-Frequency Sanity Check at 424.23 THz (QNM + 2D Green vs COMSOL ewfd)
%  Verifies both static QNM completeness inside the cavity and accuracy of the 2D free-space
%  Green's function exterior reconstruction BEFORE turning on temporal modulation.
f0_THz  = 424.23;                  % Target cavity resonance frequency Re[f_alpha] [THz]
omega0  = 2 * pi * f0_THz * 1e12;  % Angular frequency [rad/s]
k0      = omega0 / c0;             % Free-space wavenumber [1/m]
phi0    = pi / 2;                  % Incident phase matching COMSOL ewte [rad]
r_probe = [350e-9; -47.503e-9];    % External probe 150 nm past rightmost vertex [m]

% Incident plane wave phasor (exp(-i*w*t) convention) at cavity Gauss points & external probe
E_inc_cav_424 = exp(1i * (k0 * QNM.coord(1,:) + phi0)); % [1 x N_pts]
E_inc_prb_424 = exp(1i * (k0 * r_probe(1)     + phi0)); % scalar

% Static modal excitation amplitude: a_m(w0) = [w0 / (w_m - w0)] * eps0*(eps_u-eps_b) * int E_m*E_inc dS
w_area = reshape(QNM.mesh_vol, 1, []);   % [1 x N_pts] 6-pt Dunavant triangle Gauss weights [m^2]
Ez_sel = QNM.Ez(Target_Indices, :);      % [n_sub x N_pts] normalized static QNM fields inside cavity
w_sel  = QNM.omega(Target_Indices);      % [n_sub x 1] complex static QNM eigenfrequencies [rad/s]
ov_424 = eps0 * (QNM.eps_u - QNM.eps_b) * ((Ez_sel .* w_area) * E_inc_cav_424.');
a_stat = (omega0 ./ (w_sel - omega0)) .* ov_424;

% Reconstruct total internal field E_in = E_inc + sum_m a_m E_m, then radiate to r_probe via 2D Green
E_in_424       = E_inc_cav_424 + (a_stat.' * Ez_sel);
R_vec          = hypot(r_probe(1) - QNM.coord(1,:), r_probe(2) - QNM.coord(2,:));
G0_424         = (1i / 4) * besselh(0, 1, k0 * R_vec); % Exact 2D outgoing Green's function (exp(-i*w*t))
Ez_sca_qnm_424 = (k0^2) * (QNM.eps_u - QNM.eps_b) * sum(G0_424 .* E_in_424 .* w_area);
Ez_tot_qnm_424 = E_inc_prb_424 + Ez_sca_qnm_424;

fprintf('\n--- Static Verification at 424.23 THz, probe (350, -47.503) nm ---\n');
fprintf('  COMSOL ewfd ref : Ez_tot = %+.4f %+.4fi (|Ez_tot| = %.4f), |Ez_sca| = %.4f\n', ...
    real(QNM.ref_424_Ez_tot), imag(QNM.ref_424_Ez_tot), abs(QNM.ref_424_Ez_tot), abs(QNM.ref_424_Ez_sca));
fprintf('  2D QNM + Green  : Ez_tot = %+.4f %+.4fi (|Ez_tot| = %.4f), |Ez_sca| = %.4f\n', ...
    real(Ez_tot_qnm_424), imag(Ez_tot_qnm_424), abs(Ez_tot_qnm_424), abs(Ez_sca_qnm_424));
fprintf('  Relative error  : |Ez_tot| = %.2f%% | complex Ez_tot = %.2f%%\n\n', ...
    100*abs(abs(Ez_tot_qnm_424) - abs(QNM.ref_424_Ez_tot))/abs(QNM.ref_424_Ez_tot), ...
    100*abs(Ez_tot_qnm_424 - QNM.ref_424_Ez_tot)/abs(QNM.ref_424_Ez_tot));

%% Step 4: Configure Time-Domain IDFT Parameters & Solve All 3 Modulation Regimes
SimCfg = struct();
SimCfg.omega0         = omega0;     % Incident carrier angular frequency [rad/s]
SimCfg.E0             = 1.0;        % Incident plane-wave amplitude [V/m]
SimCfg.phi0           = phi0;       % Incident initial phase [rad]
SimCfg.r_probe        = r_probe;    % External probe coordinates [m]
SimCfg.N_fft          = 4096;       % Number of uniform FFT frequency samples
SimCfg.T_fft          = 400e-15;    % 400 fs IDFT period (zero wrap-around aliasing on [0, 115] fs)
SimCfg.f_band_max_THz = 1800;       % Active spectral cutoff [THz]
SimCfg.eta_min        = 0.025e15;   % Minimum Bromwich shift Im(w) [rad/s] for smooth causal turn-on
SimCfg.eta_margin     = 0.020e15;   % Extra Bromwich margin above unstable lasing pole (eps = 1.0)

eps_list  = [0, 0.472, 1.0];                 % Three Fig. 6(c) modulation depths
caseNames = {'eps0', 'eps0p472', 'eps1'};    % Struct field keys

Params_base = struct();
Params_base.Omega     = 2 * omega0; % Parametric pumping frequency Omega = 2*Re[omega_alpha]
Params_base.phi_mod   = pi;         % Modulation phase matching COMSOL ewte time origin
Params_base.n_floquet = 2;          % Floquet harmonic cutoff (n = -2..+2; converged for eps <= 1)

FQNM_Results = struct();
FQNM_Results.f0_THz       = f0_THz;
FQNM_Results.r_probe_nm   = r_probe * 1e9;
FQNM_Results.n_modes_used = numel(Target_Indices);
FQNM_Results.n_floquet    = Params_base.n_floquet;
FQNM_Results.cases        = struct();

t_total_fqnm = tic;
for k = 1:numel(eps_list)
    eps_val = eps_list(k);
    cn      = caseNames{k};
    Params  = Params_base;
    Params.eps_mod = eps_val;
    if eps_val == 0
        Params.n_floquet = 1; % Static limit requires no sideband coupling
    end

    fprintf('=== Case %d/3: eps = %.3f (%s), n_modes = %d, n_floquet = %d ===\n', ...
        k, eps_val, cn, numel(Target_Indices), Params.n_floquet);
    t_case = tic;

    % Step 4a: Build & diagonalize exact 1/eps(t) chain-rule Floquet-QNM Hamiltonian HF
    Floquet = Fmatrix_2D_Dielectric(QNM, Params, Target_Indices);

    % Track the dominant hybrid parametric pole near f0_THz (crosses Im(f_F)=0 at eps ~ 0.472!)
    f_F_THz   = Floquet.omega_F / (2 * pi * 1e12);
    near_res  = find(abs(real(f_F_THz) - f0_THz) < 15);
    [~, imax] = max(imag(f_F_THz(near_res)));
    f_para    = f_F_THz(near_res(imax));
    fprintf('   -> Dominant Floquet pole near %.2f THz: f_F = %.4f %+.4fi THz (Gram err=%.2e)\n', ...
        f0_THz, real(f_para), imag(f_para), Floquet.Gram_err);

    % Step 4b: Solve frequency-domain modal excitation -> 2D Green exterior field -> Bromwich IDFT
    Res     = Calculate_Excitation_2D_Green_TD(QNM, Target_Indices, Floquet, Params, SimCfg);
    dt_case = toc(t_case);
    fprintf('   -> Completed in %.2f s!\n\n', dt_case);

    % Archive all waveforms, poles, and runtime metrics for this modulation depth
    FQNM_Results.cases.(cn).eps_mod       = eps_val;
    FQNM_Results.cases.(cn).f_para_THz    = f_para;
    FQNM_Results.cases.(cn).omega_F       = Floquet.omega_F;
    FQNM_Results.cases.(cn).delta_kappa_0 = Floquet.delta_kappa_k(Floquet.max_k + 1);
    FQNM_Results.cases.(cn).t_fs          = Res.t_fs;
    FQNM_Results.cases.(cn).Ez_tot        = Res.Ez_tot_t;
    FQNM_Results.cases.(cn).Ez_sca        = Res.Ez_sca_t;
    FQNM_Results.cases.(cn).Ez_inc        = Res.Ez_inc_t;
    FQNM_Results.cases.(cn).eta           = Res.eta;
    FQNM_Results.cases.(cn).runtime_s     = dt_case;
end
FQNM_Results.total_runtime_s = toc(t_total_fqnm);
fprintf('>>> ALL 3 Floquet-QNM + Green + IDFT cases finished in %.2f s total! <<<\n', ...
    FQNM_Results.total_runtime_s);

save(fullfile(dataDir, 'FQNM_2D_TimeDomain_Results.mat'), 'FQNM_Results');

%% Step 5: Publication Figure 1 — Stacked Time-Domain Benchmark (Unified Floquet Style)
%  Loads reference COMSOL 4th-order DG time-domain data (fig6cd_results.mat) and digitized
%  Canos Valero et al. Fig. 6(c) waveforms (paper_fig6c_data.mat) from Data/.
comsolMat = fullfile(dataDir, 'fig6cd_results.mat');
paperMat  = fullfile(dataDir, 'paper_fig6c_data.mat');
if ~exist(comsolMat, 'file')
    fprintf('  [Fig. 6] COMSOL transient reference not found. Auto-running run_COMSOL_2D_OpenPTC_Transient_ewte...\n');
    try
        run_COMSOL_2D_OpenPTC_Transient_ewte(dataDir, f0_THz, 1:3, true);
    catch ME
        fprintf('  [Fig. 6] Warning: could not run COMSOL ewte reference (%s). Proceeding without COMSOL curve.\n', ME.message);
    end
end
hasComsol = exist(comsolMat, 'file') == 2;
hasPaper  = exist(paperMat, 'file') == 2;

if hasComsol, CData = load(comsolMat); end
if hasPaper,  PData = load(paperMat);  end

T = floquet_plot_theme(); % Load shared Floquet modulation font, palette, and axis style

fig = figure('Color', 'w', 'Visible', 'off', 'Position', [80, 60, 920, 780], ...
    'Name', 'Benchmark: Canos Valero LPR 2026 (20:e71318) Fig. 6(c)');
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'none', 'Padding', 'loose');

case_tags = {'\epsilon = 0', '\epsilon = 0.472', '\epsilon = 1'};
ylims_c   = [-1.25, 1.25; -1.35, 1.35; -4.60, 4.60];
yticks_c  = {[-1, 0, 1], [-1, 0, 1], [-4, 0, 4]};
x_ticks   = [0, 20, 40, 60, 80, 100];

fprintf('\n================ Comparison: 2D Floquet-QNM (IDFT + Green) vs COMSOL 4th-DG ================\n');
ax_list = gobjects(1, 3);
for k = 1:3
    cn     = caseNames{k};
    tf     = FQNM_Results.cases.(cn).t_fs;
    ef     = FQNM_Results.cases.(cn).Ez_tot;
    mask_f = tf <= 115; % Display window [0, 115] fs matching Fig. 6(c)
    tf     = tf(mask_f);
    ef     = ef(mask_f);

    ax = nexttile(tl, k);
    ax_list(k) = ax;
    hold(ax, 'on');

    if hasPaper
        tp = PData.cases.(cn).t_fs;
        ep = PData.cases.(cn).Ez;
        plot(ax, tp, ep, ':', 'Color', [0.30, 0.30, 0.30], 'LineWidth', 1.35, ...
            'DisplayName', 'Canos Valero et al. (LPR 2026)');
    end

    % Primary curve: Floquet-QNM (Signature Blue Solid)
    plot(ax, tf, ef, '-', 'Color', T.c_qnm, 'LineWidth', T.lineWidthMain, ...
        'DisplayName', 'Floquet-QNM');

    metric_txt = '';
    if hasComsol
        tc = CData.cases.(cn).t_fs;
        if isfield(CData.cases.(cn), 'Ez_probe_ym47')
            ec = CData.cases.(cn).Ez_probe_ym47;
        else
            ec = CData.cases.(cn).Ez_total;
        end
        % Reference curve: COMSOL time-domain simulation (Signature Orange Dashed)
        plot(ax, tc, ec, '--', 'Color', T.c_ref, 'LineWidth', T.lineWidthRef + 0.15, ...
            'DisplayName', 'COMSOL');

        % Quantitative accuracy metrics on COMSOL time grid
        ef_on_tc = interp1(tf, ef, tc, 'linear');
        rmse_c   = sqrt(mean((ef_on_tc - ec).^2));
        cc       = corrcoef(ef_on_tc, ec);
        corr_c   = cc(1, 2);
        late     = tc >= 95;
        amp_c    = max(abs(ec(late)));
        amp_f    = max(abs(ef_on_tc(late)));
        fprintf('  %-8s | COMSOL late-amp=%.3f vs FQNM=%.3f (%+.1f%%) | corr=%.4f | RMSE=%.4f\n', ...
            cn, amp_c, amp_f, 100*(amp_f - amp_c)/amp_c, corr_c, rmse_c);
        metric_txt = sprintf('r = %.3f', corr_c);
    end
    hold(ax, 'off');

    T.style_axis(ax, T, x_ticks, 0, 115);
    ylim(ax, ylims_c(k, :));
    yticks(ax, yticks_c{k});
    ylabel(ax, 'E_z (V/m)', 'FontName', T.fontName, 'FontSize', T.fontSize);

    % Inside-panel regime label
    text(ax, 0.02, 0.86, case_tags{k}, 'Units', 'normalized', ...
        'FontSize', T.fontSize, 'FontName', T.fontName, 'Interpreter', 'tex', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

    if k == 1
        lg = legend(ax, 'Location', 'northeast', 'Orientation', 'horizontal');
        set(lg, 'FontSize', T.fontSizeSmall, 'FontName', T.fontName);
        legend(ax, 'boxoff');
    end
    if k < 3
        set(ax, 'XTickLabel', []);
    else
        xlabel(ax, 't (fs)', 'FontName', T.fontName, 'FontSize', T.fontSize);
    end
end

add_panel_labels(fig, { ...
    ax_list(1), '(a)', -74, +4, -1, 0; ...
    ax_list(2), '(b)', -74, +4, +1, 0; ...
    ax_list(3), '(c)', -74, +4, +1, 0  ...
}, 20);

outPng = fullfile(dataDir, 'Benchmark_CanosValero_LPR2026_Fig6_TimeDomain.png');
outPdf = fullfile(dataDir, 'Benchmark_CanosValero_LPR2026_Fig6_TimeDomain.pdf');
outFig = fullfile(dataDir, 'Benchmark_CanosValero_LPR2026_Fig6_TimeDomain.fig');
exportgraphics(fig, outPng, 'Resolution', 400);
exportgraphics(fig, outPdf, 'ContentType', 'vector');
savefig(fig, outFig);
if usejava('desktop')
    set(fig, 'Visible', 'on');
    figure(fig);
    drawnow;
end
fprintf('\nSaved Canos Valero LPR 2026 Fig. 6 benchmark time-domain figures:\n  %s\n  %s\n', outPng, outPdf);

%% Step 6: Publication Figure 2 — Floquet Quasi-Eigenfrequency Trajectory
%  Visualizes the parametric pole splitting near 424.23 THz as eps increases from 0 -> 0.472 -> 1.0:
%  one hybrid eigenmode drops into deeper loss while its partner crosses Im(f_F) = 0 into lasing gain!
figE = figure('Color', 'w', 'Visible', 'off', 'Position', [120, 120, 760, 440], ...
    'Name', 'Benchmark: Canos Valero LPR 2026 (20:e71318) Fig. 6 Pole Trajectory');
axE = axes(figE);
hold(axE, 'on');

cols = [T.c_qnm; T.c_alt; T.c_ref];
mks  = {'s', 'o', '^'};
for k = 1:3
    cn     = caseNames{k};
    wF_THz = FQNM_Results.cases.(cn).omega_F / (2 * pi * 1e12);
    sel_p  = real(wF_THz) >= 350 & real(wF_THz) <= 500 & imag(wF_THz) >= -15 & imag(wF_THz) <= 10;
    scatter(axE, real(wF_THz(sel_p)), imag(wF_THz(sel_p)), 54, cols(k, :), mks{k}, ...
        'LineWidth', 1.5, 'DisplayName', sprintf('\\epsilon = %.3g', eps_list(k)));
end
yline(axE, 0, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.1, 'DisplayName', 'Im(f_F) = 0');
xline(axE, f0_THz, ':', 'Color', [0.60 0.60 0.60], 'LineWidth', 1.0, 'HandleVisibility', 'off');
hold(axE, 'off');

T.style_axis(axE, T, [380, 400, 420, 440, 460, 480], 370, 480);
ylim(axE, [-12, 6]);
yticks(axE, [-12, -6, 0, 6]);
xlabel(axE, 'Re[f_F] (THz)', 'FontName', T.fontName, 'FontSize', T.fontSize);
ylabel(axE, 'Im[f_F] (THz)', 'FontName', T.fontName, 'FontSize', T.fontSize);
lgE = legend(axE, 'Location', 'northwest');
set(lgE, 'FontSize', T.fontSizeSmall, 'FontName', T.fontName);
legend(axE, 'boxoff');

outEigPng = fullfile(dataDir, 'Benchmark_CanosValero_LPR2026_Fig6_Eigenvalues.png');
outEigPdf = fullfile(dataDir, 'Benchmark_CanosValero_LPR2026_Fig6_Eigenvalues.pdf');
exportgraphics(figE, outEigPng, 'Resolution', 240);
exportgraphics(figE, outEigPdf, 'ContentType', 'vector');
close(figE);
fprintf('Saved Canos Valero LPR 2026 Fig. 6 benchmark eigenvalue figures:\n  %s\n  %s\n', outEigPng, outEigPdf);
%% <<<<<<<<<<<<<<<<<<<<<<<< [END BENCHMARK: Canos Valero et al. LPR 2026 Fig. 6] <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
