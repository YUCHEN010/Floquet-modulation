% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   save_comsol_model.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Saves a COMSOL Multiphysics model (.mph) to disk (default directory:
%   FUSION/Saved_Models/). When called after a study finishes (opts.mode =
%   'emw_3d', 'emw_2d_axisym', or 'ewte_2d'), automatically creates native
%   COMSOL Result Plot Groups (|E| or Ez field maps and probe time series)
%   and Evaluation Tables (eigenfrequencies / probe waveforms) inside the
%   .mph file so every solved benchmark can be inspected directly in the
%   COMSOL GUI with both data and plots preserved.
%
%   Usage:
%     mphPath = save_comsol_model(model, model_tag, opts)
%
%   Options (all optional fields of struct opts):
%     opts.save_mph  : [bool]   Save .mph file (default: true).
%     opts.save_dir  : [char]   Target folder (default: FUSION/Saved_Models).
%     opts.mph_path  : [char]   Exact output file path (overrides save_dir).
%     opts.mode      : [char]   'build' (default), 'emw_3d', 'emw_2d_axisym',
%                               or 'ewte_2d'.
%     opts.map_plane : [char]   'XY' or 'XZ' slice plane for 'emw_3d'.
%     opts.solnum    : [int]    Optional eigenmode index for plot preview.
%     opts.probe_nm  : [1x2]    [x_nm, y_nm] probe coordinates for 'ewte_2d'.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function mphPath = save_comsol_model(model, model_tag, opts)
    if nargin < 2 || isempty(model_tag), model_tag = 'FUSION_COMSOL_Model'; end
    if nargin < 3 || isempty(opts),      opts      = struct();              end

    mphPath = '';
    if isfield(opts, 'save_mph') && ~isempty(opts.save_mph) && ~logical(opts.save_mph)
        return;
    end

    mode = 'build';
    if isfield(opts, 'mode') && ~isempty(opts.mode)
        mode = lower(char(opts.mode));
    end

    % Attach native COMSOL result plots and data tables for solved benchmarks
    switch mode
        case 'emw_3d'
            add_emw_3d_results(model, opts);
        case 'emw_static_3d'
            add_emw_static_3d_results(model, opts);
        case 'emw_2d_axisym'
            add_emw_2d_results(model, opts);
        case 'ewte_2d'
            add_ewte_2d_results(model, opts);
        otherwise
            % 'build': save geometry/physics/mesh right after model construction
    end

    % Resolve output .mph path
    if isfield(opts, 'mph_path') && ~isempty(opts.mph_path)
        mphPath = char(opts.mph_path);
        outDir  = fileparts(mphPath);
    else
        if isfield(opts, 'save_dir') && ~isempty(opts.save_dir)
            outDir = char(opts.save_dir);
        else
            fusionRoot = fileparts(fileparts(mfilename('fullpath')));
            outDir     = fullfile(fusionRoot, 'Saved_Models');
        end
        safeTag = regexprep(char(model_tag), '[^\w\-\.]', '_');
        if ~endsWith(safeTag, '.mph', 'IgnoreCase', true)
            safeTag = [safeTag '.mph'];
        end
        mphPath = fullfile(outDir, safeTag);
    end

    if ~isempty(outDir) && ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    mphsave(model, mphPath);
    if strcmp(mode, 'build')
        fprintf('  [FUSION] Saved COMSOL model -> %s\n', mphPath);
    else
        fprintf('  [FUSION] Saved SOLVED COMSOL model (with data & plots, mode=%s) -> %s\n', mode, mphPath);
    end
end

% -------------------------------------------------------------------------
% Helper 1: 3D emw eigenfrequency plot (slice |E|) + QNM eigenfrequency table
% -------------------------------------------------------------------------
function add_emw_3d_results(model, opts)
    try
        % 1) Global Evaluation Table of QNM_omega, QN, eta_PML
        try model.result.table.remove('tbl_qnm'); catch, end
        tbl = model.result.table.create('tbl_qnm', 'Table');
        tbl.label('QNM Eigenfrequencies & Diagnostics');
        try model.result.numerical.remove('gev_qnm'); catch, end
        gev = model.result.numerical.create('gev_qnm', 'EvalGlobal');
        gev.label('QNM Eigenfrequencies');
        gev.set('data', 'dset1');
        gev.set('expr', {'QNM_omega/(2*pi*1e12)', 'QN', 'eta_PML'});
        gev.set('descr', {'Eigenfrequency (THz)', 'Sauvan Norm QN', 'PML Energy Ratio'});
        gev.set('table', 'tbl_qnm');
        gev.setResult;
    catch ME
        fprintf('  [FUSION] Note: could not populate tbl_qnm (%s)\n', ME.message);
    end

    try
        % 2) 3D Slice Plot Group of Electric Field Norm |E|
        try model.result.remove('pg_E'); catch, end
        pg = model.result.create('pg_E', 'PlotGroup3D');
        pg.label('Electric Field Norm |E| (QNM)');
        pg.set('data', 'dset1');
        if isfield(opts, 'solnum') && ~isempty(opts.solnum)
            pg.set('looplevel', {num2str(opts.solnum(1))});
        end
        slc = pg.create('slc1', 'Slice');
        slc.set('expr', 'emw.normE');
        slc.set('descr', 'Electric field norm |E| (V/m)');
        plane = 'XY';
        if isfield(opts, 'map_plane') && ~isempty(opts.map_plane)
            plane = upper(char(opts.map_plane));
        end
        if strcmp(plane, 'XZ')
            slc.set('quickplane', 'zx');
            slc.set('quickynumber', 1);
        else
            slc.set('quickplane', 'xy');
            slc.set('quickznumber', 1);
        end
        slc.set('colortable', 'RainbowLight');
        pg.run;
    catch ME
        fprintf('  [FUSION] Note: could not build 3D pg_E plot (%s)\n', ME.message);
    end
end

% -------------------------------------------------------------------------
% Helper 2: 2D axisymmetric emw eigenfrequency plot (surface |E|) + QNM table
% -------------------------------------------------------------------------
function add_emw_2d_results(model, opts)
    try
        try model.result.table.remove('tbl_qnm'); catch, end
        tbl = model.result.table.create('tbl_qnm', 'Table');
        tbl.label('Axisymmetric QNM Eigenfrequencies');
        try model.result.numerical.remove('gev_qnm'); catch, end
        gev = model.result.numerical.create('gev_qnm', 'EvalGlobal');
        gev.label('QNM Eigenfrequencies');
        gev.set('data', 'dset1');
        gev.set('expr', {'QNM_omega/(2*pi*1e12)', 'QN'});
        gev.set('descr', {'Eigenfrequency (THz)', 'Sauvan Norm QN'});
        gev.set('table', 'tbl_qnm');
        gev.setResult;
    catch ME
        fprintf('  [FUSION] Note: could not populate tbl_qnm (%s)\n', ME.message);
    end

    try
        try model.result.remove('pg_E'); catch, end
        pg = model.result.create('pg_E', 'PlotGroup2D');
        pg.label('Electric Field Norm |E| (Axisym QNM)');
        pg.set('data', 'dset1');
        if isfield(opts, 'solnum') && ~isempty(opts.solnum)
            pg.set('looplevel', {num2str(opts.solnum(1))});
        end
        srf = pg.create('surf1', 'Surface');
        srf.set('expr', 'emw.normE');
        srf.set('descr', 'Electric field norm |E| (V/m)');
        srf.set('colortable', 'RainbowLight');
        pg.run;
    catch ME
        fprintf('  [FUSION] Note: could not build 2D pg_E plot (%s)\n', ME.message);
    end
end

% -------------------------------------------------------------------------
% Helper 3: 2D ewte transient benchmark plots (Ez surface + Probe 1D curve + Table)
% -------------------------------------------------------------------------
function add_ewte_2d_results(model, opts)
    probe_nm = [350, -47.503];
    if isfield(opts, 'probe_nm') && numel(opts.probe_nm) == 2
        probe_nm = opts.probe_nm;
    end

    % 1) 2D Surface Plot of ewte.Ez
    try
        try model.result.remove('pg_Ez'); catch, end
        pg2 = model.result.create('pg_Ez', 'PlotGroup2D');
        pg2.label('Electric Field Ez(x,y,t)');
        pg2.set('data', 'dset1');
        srf = pg2.create('surf1', 'Surface');
        srf.set('expr', 'ewte.Ez');
        srf.set('descr', 'Electric field Ez (V/m)');
        srf.set('colortable', 'WaveLight');
        pg2.run;
    catch ME
        fprintf('  [FUSION] Note: could not build pg_Ez plot (%s)\n', ME.message);
    end

    % 2) Cut Point 2D + 1D Probe Waveform Plot + Numerical Table of Ez(t)
    try
        try model.result.dataset.remove('cpt_probe'); catch, end
        cpt = model.result.dataset.create('cpt_probe', 'CutPoint2D');
        cpt.label('External Probe (350, -47.503) nm');
        cpt.set('data', 'dset1');
        cpt.set('pointx', sprintf('%.6g', probe_nm(1)));
        cpt.set('pointy', sprintf('%.6g', probe_nm(2)));

        try model.result.remove('pg_probe'); catch, end
        pg1 = model.result.create('pg_probe', 'PlotGroup1D');
        pg1.label(sprintf('Probe Ez(t) at (%.1f, %.3f) nm', probe_nm(1), probe_nm(2)));
        pg1.set('data', 'cpt_probe');
        pg1.set('xlabel', 't (fs)');
        pg1.set('ylabel', 'E_z (V/m)');
        ptg = pg1.create('ptgr1', 'PointGraph');
        ptg.set('expr', 'ewte.Ez');
        ptg.set('descr', 'Total electric field Ez (V/m)');
        pg1.run;

        try model.result.table.remove('tbl_probe'); catch, end
        tbl = model.result.table.create('tbl_probe', 'Table');
        tbl.label('Probe Time-Domain Waveform Ez(t)');
        try model.result.numerical.remove('pev_probe'); catch, end
        pev = model.result.numerical.create('pev_probe', 'EvalPoint');
        pev.label('Probe Ez(t)');
        pev.set('data', 'cpt_probe');
        pev.set('expr', {'ewte.Ez'});
        pev.set('descr', {'Ez (V/m)'});
        pev.set('table', 'tbl_probe');
        pev.setResult;
    catch ME
        fprintf('  [FUSION] Note: could not build ewte probe plot/table (%s)\n', ME.message);
    end
end

% -------------------------------------------------------------------------
% Helper 4: 3D emw static frequency-domain benchmark (sigma_sca 1D plot +
%           3D |E| slice plot + Global Evaluation Table)
% -------------------------------------------------------------------------
function add_emw_static_3d_results(model, opts)
    dset = 'dset1';
    if isfield(opts, 'dataset') && ~isempty(opts.dataset)
        dset = char(opts.dataset);
    end

    % 1) Global Evaluation Table of frequency, sigma_sca, sigma_ext, sigma_abs
    try
        try model.result.table.remove('tbl_sigma_sca'); catch, end
        tbl = model.result.table.create('tbl_sigma_sca', 'Table');
        tbl.label('Static Full-Wave Scattering Cross Section');
        try model.result.numerical.remove('gev_sigma'); catch, end
        gev = model.result.numerical.create('gev_sigma', 'EvalGlobal');
        gev.label('Scattering Cross Section Table');
        gev.set('data', dset);
        gev.set('expr', {'2*pi*freq/w_norm_ref', 'sigma_sca_norm', 'sigma_sca', 'sigma_ext', 'sigma_abs'});
        gev.set('descr', {'omega/omega_p', 'sigma_sca / a_s', 'sigma_sca (m^2)', 'sigma_ext (m^2)', 'sigma_abs (m^2)'});
        gev.set('table', 'tbl_sigma_sca');
        gev.setResult;
    catch ME
        fprintf('  [FUSION] Note: could not populate tbl_sigma_sca (%s)\n', ME.message);
    end

    % 2) 1D Global Spectrum Plot of normalized scattering cross section
    try
        try model.result.remove('pg_sigma_sca'); catch, end
        pg1 = model.result.create('pg_sigma_sca', 'PlotGroup1D');
        pg1.label('Static Scattering Cross Section (COMSOL Benchmark)');
        pg1.set('data', dset);
        pg1.set('xlabel', 'Frequency (Hz)');
        pg1.set('ylabel', 'Normalized scattering cross section \sigma_{sca} / a_s');
        glb = pg1.create('glob1', 'Global');
        glb.set('expr', {'sigma_sca_norm'});
        glb.set('descr', {'\sigma_{sca} / a_s (COMSOL Full-Wave)'});
        pg1.run;
    catch ME
        fprintf('  [FUSION] Note: could not build 1D pg_sigma_sca plot (%s)\n', ME.message);
    end

    % 3) 3D Electric Field Norm |E| Slice Plot at peak resonance frequency
    try
        try model.result.remove('pg_E_static'); catch, end
        pg3 = model.result.create('pg_E_static', 'PlotGroup3D');
        pg3.label('Static Electric Field Norm |E| (COMSOL Benchmark)');
        pg3.set('data', dset);
        if isfield(opts, 'solnum') && ~isempty(opts.solnum)
            pg3.set('looplevel', {num2str(opts.solnum(1))});
        end
        slc = pg3.create('slc1', 'Slice');
        slc.set('expr', 'emw.normE');
        slc.set('descr', 'Electric field norm |E| (V/m)');
        plane = 'XY';
        if isfield(opts, 'map_plane') && ~isempty(opts.map_plane)
            plane = upper(char(opts.map_plane));
        end
        if strcmp(plane, 'XZ')
            slc.set('quickplane', 'zx');
            slc.set('quickynumber', 1);
        else
            slc.set('quickplane', 'xy');
            slc.set('quickznumber', 1);
        end
        slc.set('colortable', 'RainbowLight');
        pg3.run;
    catch ME
        fprintf('  [FUSION] Note: could not build 3D pg_E_static plot (%s)\n', ME.message);
    end
end
