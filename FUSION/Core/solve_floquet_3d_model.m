% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   solve_floquet_3d_model.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained Floquet-QNM solver driver for all five 3D plasmonic
%   structures in PRE EX12592, built on Causal Second-Order Dual
%   Lorentz-Drude PML static QNM bases (ZERO MAN 8.3 dependencies!):
%     'SphereF'        (Figs. 2, 3, 8)
%     'NanorodF'       (Figs. 4, 9)
%     'BowtieF'        (Figs. 4, 10)
%     'DolmenF'        (Figs. 4, 11)
%     'CubesubstrateF' (Figs. 5, 12)
%
%   Key Features:
%     - Loads pre-extracted Dual-LD PML static QNM + 2D modal field slice
%       caches from FUSION/Cached_Data/Cache_<model>.mat (~0.1-0.4 s).
%     - Negative-frequency conjugate-twin QNMs ENABLED BY DEFAULT
%       (Params.include_conj = true).
%     - Exact product-rule spectral convolution ENABLED BY DEFAULT
%       (Params.exact_conv = true).
%     - Exact analytical 3-layer Fresnel background field for
%       CubesubstrateF via compute_multilayer_bg_field.m.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function res = solve_floquet_3d_model(modelName, Params, cfgOverride)
    if nargin < 2 || isempty(Params), Params = struct(); end
    if nargin < 3 || isempty(cfgOverride), cfgOverride = struct(); end

    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    cacheDir   = fullfile(fusionRoot, 'Cached_Data');
    refDir     = fullfile(fusionRoot, 'Reference_Data');
    schemDir   = fullfile(fusionRoot, 'Schematics');

    if ~isfield(Params, 'include_conj'),    Params.include_conj    = true;  end
    if ~isfield(Params, 'exact_conv'),      Params.exact_conv      = true;  end
    if ~isfield(Params, 'Mr'),              Params.Mr              = 0;     end
    if ~isfield(Params, 'verbose'),         Params.verbose         = true;  end
    if ~isfield(Params, 'need_static_ref'), Params.need_static_ref = false; end

    t_load = tic;
    cacheFile = fullfile(cacheDir, ['Cache_' modelName '.mat']);
    if ~exist(cacheFile, 'file')
        fprintf('  [FUSION] Cache not found for %s. Auto-extracting static QNMs via COMSOL LiveLink...\n', modelName);
        run_extract_all_dual_pml_QNMs({modelName});
        if ~exist(cacheFile, 'file')
            error('solve_floquet_3d_model:MissingCache', ...
                'Auto-extraction failed to create cache: %s', cacheFile);
        end
    end
    C = load(cacheFile);
    time_load = toc(t_load);

    res = struct();
    res.modelName = modelName;
    res.time_load = time_load;

    switch modelName
        case 'SphereF'
            QNM = C.QNM;
            all_w = C.all_w; iED = C.iED; iEQ = C.iEQ; d2_ED = C.d2_ED;
            n_pos = numel(all_w);

            Phy.epsilon0 = 8.8541878128e-12;
            Phy.mu0      = 4 * pi * 1e-7;
            Phy.c        = 299792458.0;
            Mat.eps_inf   = 3.0;
            nfactor       = 1.3659e16;
            Mat.omegap_Ag = nfactor / sqrt(Mat.eps_inf);
            Mat.omega0_Ag = 0.0;
            Mat.gamma     = 0.0023 * nfactor;
            Mat.eps_b     = 1.0;

            r0 = 30e-9; as = pi * r0^2;
            xmin = 0.30; xmax = 0.65; x_ticks = [0.30, 0.45, 0.60];

            % Select [ED, EQ + top 2 radiative Dual-LD PML] positive modes
            is_pml = imag(all_w) / nfactor > 0.05;
            sc_pml = (abs(d2_ED(1:n_pos)) + abs(d2_ED(n_pos + (1:n_pos)))) .* is_pml;
            sc_pml([iED, iEQ]) = 0;
            [~, rk_pml] = sort(sc_pml, 'descend');

            n_pml_keep = 0;
            if isfield(cfgOverride, 'n_pml_keep'), n_pml_keep = cfgOverride.n_pml_keep; end
            n_pml_avail = min(n_pml_keep, sum(sc_pml > 0));
            pos_modes = [iED; iEQ; rk_pml(1:n_pml_avail)];

            if Params.include_conj
                Target_Indices = [pos_modes; pos_modes + n_pos];
            else
                Target_Indices = pos_modes;
            end

            n_freqs_use = 1001;
            if isfield(cfgOverride, 'n_freqs') && ~isempty(cfgOverride.n_freqs), n_freqs_use = cfgOverride.n_freqs; end
            Comp.omegav = linspace(0.20, 0.70, n_freqs_use) * nfactor;
            Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
            Comp.K = [0 0 1]; Comp.E = [1 0 0];
            k_bg  = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', p_inc, 'y', zeros(size(p_inc)), 'z', zeros(size(p_inc)));

            FieldMap = struct();
            FieldMap.plane    = 'XZ';
            FieldMap.U_nm     = C.XZ_map.X_nm;
            FieldMap.V_nm     = C.XZ_map.Z_nm;
            FieldMap.mode_ids = [iED, iEQ];
            FieldMap.Eabs     = {C.XZ_map.Eabs_ED, C.XZ_map.Eabs_EQ};

            res.Original_Omegas = QNM.omega([iED, iEQ]);
            res.im_cap          = 0.04;
            res.imgFile         = pick_schematic(schemDir, 'Sphere');
            res.n_map_modes     = 2;
            res.r0              = r0;

        case 'NanorodF'
            QNM = C.QNM; Mat = C.Mat; Phy = C.Phy; Comp = C.Comp;
            nfactor = sqrt(Mat.eps_inf) * Mat.omegap_Ag;
            as      = (150e-9)^2;
            xmin    = 2*pi*3e8/(1200e-9)/nfactor;
            xmax    = 2*pi*3e8/(700e-9)/nfactor;
            x_ticks = [0.14, 0.17, 0.20];
            if isfield(cfgOverride, 'x_ticks'), x_ticks = cfgOverride.x_ticks; end
            if isfield(cfgOverride, 'as'), as = cfgOverride.as; end
            if isfield(cfgOverride, 'n_freqs') && ~isempty(cfgOverride.n_freqs)
                Comp.omegav = linspace(Comp.omegav(1), Comp.omegav(end), cfgOverride.n_freqs);
                Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
            end

            k_bg  = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', p_inc * Comp.E(1), 'y', p_inc * Comp.E(2), 'z', p_inc * Comp.E(3));

            n_keep = min(1, numel(C.alpham_rank));
            Target_Indices      = C.alpham_rank(1:n_keep);
            FieldMap            = C.FieldMap;
            res.Original_Omegas = QNM.omega(Target_Indices);
            res.im_cap          = Inf;
            res.imgFile         = pick_schematic(schemDir, 'Nanorod');
            res.n_map_modes     = 1;
            res.COMSOL_ref      = get_static_comsol_ref('NanorodF', C.COMSOL_ref, refDir, Params.need_static_ref);

        case 'BowtieF'
            QNM = C.QNM; Mat = C.Mat; Phy = C.Phy; Comp = C.Comp;
            nfactor = sqrt(Mat.eps_inf) * Mat.omegap_Ag;
            as      = (138e-9)^2;
            xmin    = 0.20; xmax = 0.65; x_ticks = [0.30, 0.45, 0.60];
            if isfield(cfgOverride, 'n_freqs') && ~isempty(cfgOverride.n_freqs)
                Comp.omegav = linspace(Comp.omegav(1), Comp.omegav(end), cfgOverride.n_freqs);
                Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
            end

            k_bg  = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', p_inc * Comp.E(1), 'y', p_inc * Comp.E(2), 'z', p_inc * Comp.E(3));

            n_keep = min(12, numel(C.alpham_rank));
            Target_Indices      = C.alpham_rank(1:n_keep);
            FieldMap            = C.FieldMap;
            res.Original_Omegas = QNM.omega(Target_Indices);
            res.im_cap          = Inf;
            res.imgFile         = pick_schematic(schemDir, 'Bowtie');
            res.n_map_modes     = min(12, numel(FieldMap.Eabs));
            res.COMSOL_ref      = get_static_comsol_ref('BowtieF', C.COMSOL_ref, refDir, Params.need_static_ref);

        case 'DolmenF'
            QNM = C.QNM; Mat = C.Mat; Phy = C.Phy; Comp = C.Comp;
            nfactor = sqrt(Mat.eps_inf) * Mat.omegap_Ag;
            as      = (150e-9)^2;
            xmin    = 0.15; xmax = 0.28; x_ticks = [0.16, 0.21, 0.26];
            if isfield(cfgOverride, 'n_freqs') && ~isempty(cfgOverride.n_freqs)
                Comp.omegav = linspace(Comp.omegav(1), Comp.omegav(end), cfgOverride.n_freqs);
                Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
            end

            k_bg  = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', p_inc * Comp.E(1), 'y', p_inc * Comp.E(2), 'z', p_inc * Comp.E(3));

            n_keep = min(3, numel(C.alpham_rank));
            Target_Indices      = C.alpham_rank(1:n_keep);
            FieldMap            = C.FieldMap;
            res.Original_Omegas = QNM.omega(Target_Indices);
            res.im_cap          = Inf;
            res.imgFile         = pick_schematic(schemDir, 'Dolmen');
            res.n_map_modes     = min(3, numel(FieldMap.Eabs));
            res.COMSOL_ref      = get_static_comsol_ref('DolmenF', C.COMSOL_ref, refDir, Params.need_static_ref);

        case 'CubesubstrateF'
            QNM = C.QNM; Mat = C.Mat; Phy = C.Phy; Comp = C.Comp; E_inc = C.E_inc;
            if isfield(cfgOverride, 'n_freqs') && ~isempty(cfgOverride.n_freqs) && cfgOverride.n_freqs ~= numel(Comp.omegav)
                Comp.omegav = linspace(Comp.omegav(1), Comp.omegav(end), cfgOverride.n_freqs);
                Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
                ml_cfg = struct('theta_deg', 55, 'phi_deg', 90, 'eps1', 1.0, 'eps2', 2.25, ...
                    't_gap', 8e-9, 'zin', 100e-9, 'pol', 'tm');
                ml_cfg.eps3_fun = @(w) 6.0 * (1 ...
                    - (5.37e15)^2 ./ (w.^2 - 1i * w * 6.22e13) ...
                    - (2.26e15)^2 ./ (w.^2 - (4.57e15)^2 - 1i * w * 1.33e15));
                E_inc = compute_multilayer_bg_field(QNM.coord, Comp.omegav, ml_cfg);
            end
            nfactor = sqrt(Mat.eps_inf) * Mat.omegap_Ag;
            as      = (138e-9)^2;
            xmin    = 2*pi*3e8/(750e-9)/nfactor;
            xmax    = 2*pi*3e8/(550e-9)/nfactor;
            x_ticks = [0.19, 0.22, 0.25];

            n_keep = min(3, numel(C.alpham_rank));
            Target_Indices      = C.alpham_rank(1:n_keep);
            FieldMap            = C.FieldMap;
            res.Original_Omegas = QNM.omega(Target_Indices);
            res.im_cap          = Inf;
            res.imgFile         = pick_schematic(schemDir, 'Cubeonsubstrate');
            res.n_map_modes     = min(3, numel(FieldMap.Eabs));
            res.COMSOL_ref      = get_static_comsol_ref('CubesubstrateF', C.COMSOL_ref, refDir, Params.need_static_ref);

        otherwise
            error('solve_floquet_3d_model:UnknownModel', 'Unknown model: %s', modelName);
    end

    t_floq       = tic;
    Floquet_Res  = Fmatrix(QNM, Params, Target_Indices);
    Vals         = diag(Floquet_Res.Vals);
    Exc          = Calculate_Excitation(QNM, Target_Indices, Comp, Mat, Phy, Floquet_Res, Params, E_inc);
    Exchange     = Calculate_exchange(QNM, Target_Indices, Comp, Mat, Phy, Floquet_Res, Params, Exc);
    sigma_theory = compute_floquet_scattering(Exc, Exchange, Params, as);
    time_floq    = toc(t_floq);

    res.QNM            = QNM;
    res.Mat            = Mat;
    res.Phy            = Phy;
    res.Comp           = Comp;
    res.Params         = Params;
    res.Target_Indices = Target_Indices;
    res.Floquet_Res    = Floquet_Res;
    res.Exc            = Exc;
    res.Exchange       = Exchange;
    res.sigma_theory   = sigma_theory;
    res.f_real         = real(Vals);
    res.f_imag         = imag(Vals);
    res.nfactor        = nfactor;
    res.as             = as;
    res.xmin           = xmin;
    res.xmax           = xmax;
    res.x_ticks        = x_ticks;
    res.FieldMap       = FieldMap;
    res.time_floquet   = time_floq;
    res.n_total_modes  = Floquet_Res.n_sub;
    if isfield(C, 'diagInfo'), res.diagInfo = C.diagInfo; end
end

function p = pick_schematic(schemDir, baseName)
    pTif = fullfile(schemDir, [baseName '.tif']);
    pPng = fullfile(schemDir, [baseName '.png']);
    if exist(pTif, 'file')
        p = pTif;
    else
        p = pPng;
    end
end

function ref = get_static_comsol_ref(modelName, cachedRef, refDir, needStaticRef)
    switch modelName
        case 'NanorodF',       fname = 'rodCOMSOL.mat';    vname = 'AAA';
        case 'BowtieF',        fname = 'BowtieCOMSOL.mat'; vname = 'AAA';
        case 'DolmenF',        fname = 'DolmenCOMSOL.mat'; vname = 'AAA';
        case 'CubesubstrateF', fname = 'CubeCOMSOL.mat';   vname = 'COMSOL_ref';
        otherwise,             ref = cachedRef; return;
    end
    refFile = fullfile(refDir, fname);
    if exist(refFile, 'file')
        S = load(refFile);
        if isfield(S, vname), ref = S.(vname); return; end
    end
    if needStaticRef
        fprintf('  [FUSION] Static COMSOL benchmark missing (%s). Auto-running COMSOL emw frequency sweep...\n', fname);
        ref = run_COMSOL_static_benchmark(modelName, true);
        return;
    end
    ref = cachedRef;
end
