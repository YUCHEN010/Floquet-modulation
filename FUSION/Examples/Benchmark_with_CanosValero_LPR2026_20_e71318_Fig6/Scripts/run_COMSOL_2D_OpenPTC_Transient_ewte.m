% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Canos Valero et al. LPR 2026)
% MODULE:   run_COMSOL_2D_OpenPTC_Transient_ewte.m
% -------------------------------------------------------------------------
% REFERENCE:
%   A. Canos Valero, S. Gladyshev, D. Globosits, S. Rotter, E. A. Muljarov,
%   and T. Weiss, "Revealing the Resonant Physics of Open Photonic Time
%   Crystals", Laser & Photonics Reviews 20, e71318 (2026), Fig. 6(c,d).
%   DOI: https://doi.org/10.1002/lpor.71318
%
% DESCRIPTION:
%   Full-wave COMSOL Multiphysics transient reference driver (ewte / 4th-DG)
%   that builds the 2D time-varying cavity model on demand via
%   build_OpenPTC_2D_Transient_COMSOL_model.m, solves all three modulation
%   regimes (eps = 0, 0.472, 1.0), and saves the reference waveforms and
%   field snapshots to Data/fig6cd_results.mat (without saving large binary
%   .mph files unless saveMph = true).
%
% INPUT PARAMETERS (all optional):
%   dataDir     : [char]  Output folder for fig6cd_results.mat (default ../Data).
%   f_res_THz   : [THz]   Incident carrier frequency Re(f_alpha) (default 424.23 THz).
%   caseIndices : [vec]   Subset of cases to run from [1=eps0, 2=eps0p472, 3=eps1]
%                         (default 1:3).
%   saveMph     : [bool]  false (default) skips saving ~500 MB .mph files per case;
%                         true writes fig6cd_timedomain_<case>.mph to dataDir.
%
% OUTPUT STRUCT (results, also saved to Data/fig6cd_results.mat):
%   .cases.(cn).t_fs          : Time grid [fs] (0 .. 115 fs, step 0.15 fs).
%   .cases.(cn).Ez_probe_ym47 : Total Ez(t) at primary probe (350, -47.503) nm [V/m].
%   .cases.(cn).Ez_scattered  : Scattered Ez(t) = Ez_total - Ez_inc [V/m].
%   .snapshots_normE          : |Ez(x,y)| snapshots at t = 4T, 10T, 30T (for eps = 1.0).
%
% PREREQUISITE:
%   Requires an active COMSOL Multiphysics Server (port 2036) or launch via
%   "COMSOL Multiphysics with MATLAB". (Note: Data/fig6cd_results.mat is
%   already precomputed, so run_benchmark_CanosValero_LPR2026_Fig6.m does
%   NOT need to re-run this ~12-minute full-wave reference unless desired.)
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function results = run_COMSOL_2D_OpenPTC_Transient_ewte(dataDir, f_res_THz, caseIndices, saveMph)
    scriptDir = fileparts(mfilename('fullpath'));
    if nargin < 1 || isempty(dataDir)
        dataDir = fullfile(fileparts(scriptDir), 'Data');
    end
    if ~exist(dataDir, 'dir'), mkdir(dataDir); end
    if nargin < 2 || isempty(f_res_THz),   f_res_THz   = 424.23; end
    if nargin < 3 || isempty(caseIndices), caseIndices = 1:3;    end
    if nargin < 4 || isempty(saveMph),     saveMph     = false;  end

    %% Step 1: Ensure LiveLink Connection to COMSOL Server (Port 2036)
    mliPath = 'D:\Program Files\COMSOL\COMSOL64\Multiphysics\mli';
    if exist(mliPath, 'dir') && ~contains(path, mliPath)
        addpath(mliPath);
    end
    try
        com.comsol.model.util.ModelUtil.tags;
    catch
        mphstart(2036);
    end
    import com.comsol.model.*
    import com.comsol.model.util.*

    fprintf('======================================================================\n');
    fprintf('  COMSOL 2D Transient DGTD Reference (ewte, 4th-order) — Fig. 6(c,d)\n');
    fprintf('======================================================================\n');

    %% Step 2: Configure Time Window, Output Sampling & Snapshot Grid
    eps_list  = [0, 0.472, 1.0];                 % Passive, threshold, and lasing regimes
    eps_names = {'eps0', 'eps0p472', 'eps1'};

    T_fs      = (1 / (f_res_THz * 1e12)) * 1e15; % Optical period T = 1/f (~2.357 fs)
    t_end_fs  = 115;                             % Full Fig. 6(c) display window [0, 115] fs
    dt_out_fs = 0.15;                            % Output sampling interval (~16 pts/period)
    t_snap_fs = [4*T_fs, 10*T_fs, 30*T_fs];      % Fig. 6(d) snapshot instants: 4T, 10T, 30T

    % Spatial sampling grid for Fig. 6(d) |Ez| field maps (nm)
    x_grid      = linspace(-350, 350, 201);
    y_grid      = linspace(-250, 250, 161);
    [X, Y]      = meshgrid(x_grid, y_grid);
    coords_grid = [X(:)'; Y(:)'];

    matPath = fullfile(dataDir, 'fig6cd_results.mat');
    if exist(matPath, 'file') && numel(caseIndices) < 3
        results = load(matPath);
    else
        results       = struct();
        results.cases = struct();
    end
    results.f_res_THz       = f_res_THz;
    results.T_fs            = T_fs;
    results.t_snap_fs       = t_snap_fs;
    results.eps_list        = eps_list;
    results.x_grid_nm       = x_grid;
    results.y_grid_nm       = y_grid;
    results.cav_boundary_nm = extract_cavity_contour();

    %% Step 3: Build & Solve Transient COMSOL Model for Each Modulation Amplitude
    c0         = 299792458;
    omega0_val = 2 * pi * f_res_THz * 1e12;
    k0_val     = omega0_val / c0;

    for i = caseIndices
        eps_val  = eps_list(i);
        caseName = eps_names{i};
        tag      = ['OpenPTC_Fig6cd_' caseName];
        fprintf('\n--- Running COMSOL Transient Case %d/%d: eps = %.3f (%s) ---\n', ...
            i, numel(eps_list), eps_val, caseName);

        % Build fresh 2D ewte model directly from pure-.m script (no .mph needed!)
        model = build_OpenPTC_2D_Transient_COMSOL_model(eps_val, f_res_THz, t_end_fs, dt_out_fs, tag);

        fprintf('  Solving time-domain 4th-order DGTD (0 to %g fs)...\n', t_end_fs);
        t_sol = tic;
        model.study('std1').run;
        fprintf('  Solved in %.1f s.\n', toc(t_sol));

        %% Step 4: Extract Probe Time Series Ez(t) & Optional Fig. 6(d) Field Snapshots
        t_out     = mphglobal(model, 't', 'unit', 'fs');
        probe_pts = [350, 0; 350, -47.503; 350, -25; 350, -55; 353.19, -47.503]';
        Ez_probes = mphinterp(model, 'ewte.Ez', 'coord', probe_pts); % [nt x 5]
        Ez_tot    = Ez_probes(:, 2);                                 % Primary probe (350, -47.503) nm
        Ez_inc    = cos(k0_val * (350e-9) - omega0_val * (t_out * 1e-15) + pi/2);
        Ez_sca    = Ez_tot(:) - Ez_inc(:);

        results.cases.(caseName).eps_mod      = eps_val;
        results.cases.(caseName).t_fs         = t_out(:);
        results.cases.(caseName).Ez_total     = Ez_tot(:);
        results.cases.(caseName).Ez_probe_y0  = Ez_probes(:, 1);
        results.cases.(caseName).Ez_probe_ym47= Ez_probes(:, 2);
        results.cases.(caseName).Ez_probe_ym25= Ez_probes(:, 3);
        results.cases.(caseName).Ez_probe_ym55= Ez_probes(:, 4);
        results.cases.(caseName).Ez_probe_x353= Ez_probes(:, 5);
        results.cases.(caseName).Ez_scattered = Ez_sca(:);

        % For lasing regime (eps = 1.0), sample |Ez(x,y)| maps at t = 4T, 10T, 30T
        if abs(eps_val - 1.0) < 1e-6
            snaps         = cell(1, numel(t_snap_fs));
            snap_t_actual = zeros(1, numel(t_snap_fs));
            for s = 1:numel(t_snap_fs)
                [~, tidx]        = min(abs(t_out - t_snap_fs(s)));
                snap_t_actual(s) = t_out(tidx);
                E_snap           = mphinterp(model, 'abs(ewte.Ez)', 'coord', coords_grid, 'solnum', tidx);
                snaps{s}         = reshape(E_snap, size(X));
            end
            results.snapshots_normE = snaps;
            results.snapshots_t_fs  = snap_t_actual;
        end

        % Optional binary .mph export (disabled by default to save ~1.5 GB disk space!)
        if saveMph
            mphPath = fullfile(dataDir, ['fig6cd_timedomain_' caseName '.mph']);
            mphsave(model, mphPath);
            fprintf('  Saved optional COMSOL .mph: %s\n', mphPath);
        end

        ModelUtil.remove(tag);
    end

    %% Step 5: Save Compact MATLAB Time-Domain Reference Dataset to Data/
    save(matPath, '-struct', 'results');
    fprintf('\nSaved COMSOL transient reference dataset to:\n  %s\n\n', matPath);
end

function pts = extract_cavity_contour()
    % Helper: Samples the closed cubic spline boundary of the Table S1 cavity (nm)
    vx     = [0, -200, -100, 200];
    vy     = [130, 100, -130, -47.503];
    vx_ext = [vx(end-1:end), vx, vx(1:3)];
    vy_ext = [vy(end-1:end), vy, vy(1:3)];
    t_ext  = -2:6;
    tq     = linspace(0, 4, 400);
    pts    = [spline(t_ext, vx_ext, tq)', spline(t_ext, vy_ext, tq)'];
end
