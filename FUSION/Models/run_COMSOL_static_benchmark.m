% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   run_COMSOL_static_benchmark.m   [Figs. 9, 10, 11, 12]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained COMSOL 6.4 full-wave frequency-domain (emw,
%   scattered-field formulation) static scattering benchmark runner for all
%   four 3D plasmonic structures in PRE EX12592:
%     - 'NanorodF'        -> Reference_Data/rodCOMSOL.mat
%                            Saved_Models/COMSOL_Static_NanorodF.mph
%     - 'BowtieF'         -> Reference_Data/BowtieCOMSOL.mat
%                            Saved_Models/COMSOL_Static_BowtieF.mph
%     - 'DolmenF'         -> Reference_Data/DolmenCOMSOL.mat
%                            Saved_Models/COMSOL_Static_DolmenF.mph
%     - 'CubesubstrateF'  -> Reference_Data/CubeCOMSOL.mat
%                            Saved_Models/COMSOL_Static_CubesubstrateF.mph
%
%   Each benchmark runs a single native COMSOL Frequency Domain sweep using
%   the exact self-contained 3D geometry & mesh builder (ZERO external .mph
%   templates, ZERO MAN 8.3 dependencies!), computes exact optical-theorem
%   extinction/absorption/scattering cross sections (sigma_sca = sigma_ext
%   - sigma_abs), saves the reference curve to Reference_Data/, and saves
%   the complete solved COMSOL .mph file with 1D spectrum plot (pg_sigma_sca),
%   3D electric-field slice plot (pg_E_static), and data table (tbl_sigma_sca)
%   into FUSION/Saved_Models/ for direct inspection in COMSOL GUI.
%
%   Usage:
%     COMSOL_ref = run_COMSOL_static_benchmark('NanorodF')
%     out        = run_COMSOL_static_benchmark()  % Run all 4 models
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function out = run_COMSOL_static_benchmark(targets, saveMph)
    fusionRoot = init_FUSION();
    refDir     = fullfile(fusionRoot, 'Reference_Data');
    savedDir   = fullfile(fusionRoot, 'Saved_Models');
    if ~exist(refDir,   'dir'), mkdir(refDir);   end
    if ~exist(savedDir, 'dir'), mkdir(savedDir); end

    if nargin < 2 || isempty(saveMph), saveMph = true; end

    singleMode = false;
    if nargin < 1 || isempty(targets)
        targets = {'NanorodF', 'BowtieF', 'DolmenF', 'CubesubstrateF'};
    elseif ischar(targets) || isstring(targets)
        targets    = {char(targets)};
        singleMode = true;
    end

    % Connect to COMSOL 6.4 LiveLink Server (port 2036)
    try
        com.comsol.model.util.ModelUtil.tags;
    catch
        if isempty(which('mphstart'))
            candMli = {'D:\Program Files\COMSOL\COMSOL64\Multiphysics\mli', ...
                       'C:\Program Files\COMSOL\COMSOL64\Multiphysics\mli'};
            for ic = 1:numel(candMli)
                if exist(candMli{ic}, 'dir'), addpath(candMli{ic}); break; end
            end
        end
        mphstart(2036);
    end

    results = struct();
    for k = 1:numel(targets)
        name = targets{k};
        fprintf('\n=====================================================================\n');
        fprintf('  FUSION v3.0 — COMSOL Full-Wave Static Benchmark: %s\n', name);
        fprintf('=====================================================================\n');
        t0 = tic;
        COMSOL_ref = run_single_static_3d(name, refDir, savedDir, saveMph);
        fprintf('  [%s] COMSOL static benchmark finished in %.2f s (%d frequencies).\n', ...
            name, toc(t0), size(COMSOL_ref, 2));
        results.(name) = COMSOL_ref;
    end

    if singleMode
        out = results.(targets{1});
    else
        out = results;
    end
end

function COMSOL_ref = run_single_static_3d(modelName, refDir, savedDir, saveMph)
    import com.comsol.model.*
    import com.comsol.model.util.*

    c0   = 299792458.0;
    tag  = ['COMSOL_Static_' modelName];
    opts = struct('save_mph', false);

    switch modelName
        case 'NanorodF'
            [model, cfg] = build_NanorodF_DualPML(tag, opts);
            mod1 = model.component('mod1');
            % Replace Dual-LD PML tensor with native COMSOL spherical PML for scattered-field sweep
            try mod1.variable.remove('var_pml'); catch, end
            try mod1.material.remove('mat_pml'); catch, end
            mod1.material('mat_air').selection.all;
            mod1.selection.create('sel_bg_all', 'Difference');
            mod1.selection('sel_bg_all').set('add', {'geom1_sph_pml_dom'});
            mod1.selection('sel_bg_all').set('subtract', {'sel_rod'});
            mod1.material('mat_air').selection.named('sel_bg_all');
            pml1 = mod1.coordSystem.create('pml1', 'PML');
            pml1.selection.named('sel_pml');
            pml1.set('ScalingType', 'Spherical');
            pml1.set('wavelengthSourceType', 'userDefined');
            pml1.set('typicalWavelength', '900 [nm]');

            % Frequency list: 35 wavelengths from 700 to 1200 nm
            lam_vec = linspace(700e-9, 1200e-9, 35);
            omegas  = 2 * pi * c0 ./ lam_vec;
            as_val  = (150e-9)^2;
            Eb_expr = {'0', '0', 'exp(-j*sqrt(epsilonb)*emw.k0*x)'};
            eps_bg  = 'epsilonb';
            sel_sc  = 'sel_rod';
            refFile = fullfile(refDir, 'rodCOMSOL.mat');
            varName = 'AAA';
            map_pl  = 'XZ';

        case 'BowtieF'
            [model, cfg] = build_BowtieF_DualPML(tag, opts);
            mod1 = model.component('mod1');
            try mod1.variable.remove('var_pml'); catch, end
            try mod1.material.remove('mat_pml'); catch, end
            mod1.selection.create('sel_bg_all', 'Explicit');
            mod1.selection('sel_bg_all').set([1 2 3]);
            mod1.material('mat_air').selection.named('sel_bg_all');
            pml1 = mod1.coordSystem.create('pml1', 'PML');
            pml1.selection.named('sel_pml');
            pml1.set('ScalingType', 'Spherical');
            pml1.set('wavelengthSourceType', 'userDefined');
            pml1.set('typicalWavelength', '600 [nm]');

            % Clustered frequency sweep resolving all 5 bowtie plasmon resonances (0.20..0.65*wp)
            w_n = unique([linspace(0.20, 0.30, 5), linspace(0.30, 0.40, 15), ...
                          linspace(0.40, 0.54, 7), linspace(0.54, 0.57, 9), ...
                          linspace(0.57, 0.61, 10), linspace(0.61, 0.65, 16)]);
            omegas  = w_n * cfg.Mat.nfactor;
            as_val  = (138e-9)^2;
            % z-symmetric even projection cos(k0*z) matches octant z=0 PMC BC cleanly (H=20nm << lambda)
            Eb_expr = {'cos(sqrt(epsilonb)*emw.k0*z)', '0', '0'};
            eps_bg  = 'epsilonb';
            sel_sc  = 'sel_bow';
            refFile = fullfile(refDir, 'BowtieCOMSOL.mat');
            varName = 'AAA';
            map_pl  = 'XY';

        case 'DolmenF'
            [model, cfg] = build_DolmenF_DualPML(tag, opts);
            mod1 = model.component('mod1');
            try mod1.variable.remove('var_pml'); catch, end
            try mod1.material.remove('mat_pml'); catch, end
            mod1.selection.create('sel_bg_all', 'Difference');
            mod1.selection('sel_bg_all').set('add', {'geom1_sph_pml_dom'});
            mod1.selection('sel_bg_all').set('subtract', {'sel_dol'});
            mod1.material('mat_air').selection.named('sel_bg_all');
            pml1 = mod1.coordSystem.create('pml1', 'PML');
            pml1.selection.named('sel_pml');
            pml1.set('ScalingType', 'Spherical');
            pml1.set('wavelengthSourceType', 'userDefined');
            pml1.set('typicalWavelength', '700 [nm]');

            % 40 frequencies across [0.15, 0.28]*wp resolving Fano dip & hybrid peaks
            w_n = unique([linspace(0.15, 0.18, 5), linspace(0.18, 0.24, 28), linspace(0.24, 0.28, 7)]);
            omegas  = w_n * cfg.Mat.nfactor;
            as_val  = (150e-9)^2;
            Eb_expr = {'2/sqrt(5)*exp(-j*sqrt(epsilonb)*emw.k0*z)', ...
                       '1/sqrt(5)*exp(-j*sqrt(epsilonb)*emw.k0*z)', '0'};
            eps_bg  = 'epsilonb';
            sel_sc  = 'sel_dol';
            refFile = fullfile(refDir, 'DolmenCOMSOL.mat');
            varName = 'AAA';
            map_pl  = 'XY';

        case 'CubesubstrateF'
            [model, cfg] = build_CubesubstrateF_DualPML(tag, opts);
            mod1 = model.component('mod1');
            % Replace cylindrical Dual-LD PML tensors with native COMSOL cylindrical PML
            try mod1.variable.remove('var_cyl_pml'); catch, end
            try mod1.variable.remove('var_air_pml'); catch, end
            try mod1.variable.remove('var_gap_pml'); catch, end
            try mod1.variable.remove('var_au_pml');  catch, end
            try mod1.material.remove('mat_air_pml'); catch, end
            try mod1.material.remove('mat_gap_pml'); catch, end
            try mod1.material.remove('mat_au_pml');  catch, end
            mod1.material('mat_air_phys').selection.named('sel_air_all');
            mod1.material('mat_gap_phys').selection.named('sel_gap_all');
            mod1.material('mat_au_phys').selection.named('sel_au_all');
            pml1 = mod1.coordSystem.create('pml1', 'PML');
            pml1.selection.named('sel_pml');
            pml1.set('ScalingType', 'Cylindrical');
            pml1.set('wavelengthSourceType', 'userDefined');
            pml1.set('typicalWavelength', '600 [nm]');

            % Exact closed-form 3-layer TM Fresnel background field (theta=55 deg, phi=90 deg)
            add_multilayer_fresnel_bg(model, mod1);

            % 25 clustered wavelengths across 550..750 nm resolving the gap-plasmon resonance
            lam_vec = unique([linspace(550e-9, 635e-9, 6), linspace(635e-9, 695e-9, 15), linspace(695e-9, 750e-9, 6)]);
            omegas  = 2 * pi * c0 ./ lam_vec;
            as_val  = (138e-9)^2;
            Eb_expr = {'0', 'Eb_ml_y', 'Eb_ml_z'};
            eps_bg  = 'epsilonb';
            sel_sc  = 'sel_cube';
            refFile = fullfile(refDir, 'CubeCOMSOL.mat');
            varName = 'COMSOL_ref';
            map_pl  = 'XZ';

        otherwise
            error('run_COMSOL_static_benchmark:UnknownModel', 'Unknown model: %s', modelName);
    end

    % Switch QNM_omega from eigenfrequency lambda/(-j) -> frequency-domain 2*pi*freq
    model.variable('var_g').set('QNM_omega', '2*pi*freq', 'Angular frequency for frequency-domain static benchmark');

    % Reference normalization parameters for COMSOL native tables & plots
    model.param.set('w_norm_ref', sprintf('%.15e [rad/s]', cfg.Mat.nfactor));
    model.param.set('a_s_ref',    sprintf('%.15e [m^2]',   as_val));

    % Configure emw scattered-field formulation with exact incident background field
    emw = mod1.physics('emw');
    emw.prop('BackgroundField').set('SolveFor', 'scatteredField');
    emw.prop('BackgroundField').set('Eb', Eb_expr);

    % Scatterer integration operator & exact optical-theorem cross sections
    try mod1.cpl.remove('intop_scat'); catch, end
    icpl = mod1.cpl.create('intop_scat', 'Integration');
    icpl.selection.named(sel_sc);
    icpl.set('opname', 'intScat');

    % Excess Drude permittivity in scatterer: eps_scat(w) = eps_inf*(1 - wp^2/(w^2 - w0^2 - j*w*gamma))
    try mod1.variable.remove('var_static_cs'); catch, end
    vcs = mod1.variable.create('var_static_cs');
    vcs.set('I0_pw',          ['0.5*sqrt(epsilon0_const*' eps_bg '/mu0_const) [V^2/m^2]']);
    vcs.set('eps_scat_fd',    'epsiloninf_Ag*(1 - omegap_Ag^2/(emw.omega^2 - omega0_Ag^2 - j*emw.omega*gamma_Ag))');
    vcs.set('d_eps_fd',       ['(eps_scat_fd - ' eps_bg ')']);
    vcs.set('Pexc_x',         'epsilon0_const*d_eps_fd*emw.Ex');
    vcs.set('Pexc_y',         'epsilon0_const*d_eps_fd*emw.Ey');
    vcs.set('Pexc_z',         'epsilon0_const*d_eps_fd*emw.Ez');
    % Under COMSOL e^{+j*omega*t}: P_ext = -w/2 * Im(int E_b* . P_exc dV), P_abs = -w/2 * eps0 * Im(eps_scat) * int |E|^2 dV
    vcs.set('sigma_ext',      'sym_factor*intScat(-0.5*emw.omega*imag(conj(emw.Ebx)*Pexc_x + conj(emw.Eby)*Pexc_y + conj(emw.Ebz)*Pexc_z))/I0_pw');
    vcs.set('sigma_abs',      'sym_factor*intScat(-0.5*emw.omega*epsilon0_const*imag(eps_scat_fd)*(abs(emw.Ex)^2 + abs(emw.Ey)^2 + abs(emw.Ez)^2))/I0_pw');
    vcs.set('sigma_sca',      'sigma_ext - sigma_abs');
    vcs.set('sigma_sca_norm', 'sigma_sca / a_s_ref');

    % Remove eigenfrequency study/solver and create a single Frequency Domain sweep study
    try model.sol.remove('sol1');   catch, end
    try model.study.remove('std1'); catch, end
    std_f = model.study.create('std1');
    frq   = std_f.create('freq', 'Frequency');
    frq.set('activate', {'emw', 'on'});

    f_THz = omegas / (2 * pi * 1e12);
    plist_str = strjoin(arrayfun(@(v) sprintf('%.8g[THz]', v), f_THz, 'UniformOutput', false), ' ');
    frq.set('plist', plist_str);

    fprintf('  [COMSOL emw] Solving %d-point Frequency Domain sweep (%.1f - %.1f THz, Direct solver)...\n', ...
        numel(f_THz), min(f_THz), max(f_THz));
    % Force Direct linear solver (MUMPS/PARDISO) — iterative BiCGStab diverges near plasmonic Re(eps)~-1!
    std_f.showAutoSequences('all');
    s1 = model.sol('sol1').feature('s1');
    try
        s1.feature('d1').active(true);
    catch
        try s1.create('d1', 'Direct'); s1.feature('d1').active(true); catch, end
    end
    try s1.feature('i1').active(false); catch, end
    model.sol('sol1').runAll;

    % Extract exact scattering cross-section curve from solved COMSOL frequency sweep
    [w_out, sig_sca] = mphglobal(model, {'emw.omega', 'sigma_sca'}, ...
        'solnum', 'all', 'dataset', 'dset1');
    w_out   = reshape(real(double(w_out)),   1, []);
    sig_sca = reshape(real(double(sig_sca)), 1, []);
    [w_out, ord] = sort(w_out, 'ascend');
    sig_sca = sig_sca(ord);

    COMSOL_ref = [w_out; sig_sca];
    if strcmp(varName, 'AAA')
        AAA = COMSOL_ref; %#ok<NASGU>
        save(refFile, 'AAA');
    else
        save(refFile, 'COMSOL_ref');
    end
    fprintf('  [FUSION] Saved COMSOL static benchmark curve -> %s\n', refFile);

    % Save solved COMSOL .mph model with 1D sigma_sca plot, 3D |E| slice at peak, and data table
    if saveMph
        [~, iPeak] = max(sig_sca);
        sol_peak   = ord(iPeak);
        mphPath    = fullfile(savedDir, [tag '.mph']);
        save_comsol_model(model, tag, struct( ...
            'save_mph',  true, ...
            'mode',      'emw_static_3d', ...
            'mph_path',  mphPath, ...
            'map_plane', map_pl, ...
            'solnum',    sol_peak));
    end

    try ModelUtil.remove(tag); catch, end
end

% -------------------------------------------------------------------------
% Exact closed-form 3-layer TM Fresnel standing-wave background field
% (Air z>=0 / Dielectric Spacer -tgap<=z<0 / 2-Pole Gold Mirror z<-tgap)
% for oblique illumination theta_i = 55 deg, phi = 90 deg (inc plane y-z).
% -------------------------------------------------------------------------
function add_multilayer_fresnel_bg(model, mod1)
    model.param.set('theta_inc', '55 [deg]', 'Oblique TM incidence angle');

    % Global Fresnel wavevectors & Airy coefficients (COMSOL e^{+j*omega*t} convention)
    vf = mod1.variable.create('var_ml_fresnel');
    vf.set('eps1_ml',  'epsilonb');
    vf.set('eps2_ml',  'epsilongap');
    vf.set('w_ml',     'emw.omega');
    vf.set('eps3_ml',  'epsiloninf_Au*(1 - omegap_Au_1^2/(w_ml^2 - j*w_ml*gamma_Au_1) - omegap_Au_2^2/(w_ml^2 - omega0_Au_2^2 - j*w_ml*gamma_Au_2))');
    vf.set('n1_ml',    'sqrt(eps1_ml)');
    vf.set('ky_ml',    'n1_ml*emw.k0*sin(theta_inc)');
    vf.set('kz1_ml',   'n1_ml*emw.k0*cos(theta_inc)');
    vf.set('kz2_raw',  'sqrt(eps2_ml*emw.k0^2 - ky_ml^2)');
    vf.set('kz2_ml',   'if(imag(kz2_raw)>0, -kz2_raw, kz2_raw)');
    vf.set('kz3_raw',  'sqrt(eps3_ml*emw.k0^2 - ky_ml^2)');
    vf.set('kz3_ml',   'if(imag(kz3_raw)>0, -kz3_raw, kz3_raw)');
    vf.set('r12_ml',   '(eps2_ml*kz1_ml - eps1_ml*kz2_ml)/(eps2_ml*kz1_ml + eps1_ml*kz2_ml)');
    vf.set('r23_ml',   '(eps3_ml*kz2_ml - eps2_ml*kz3_ml)/(eps3_ml*kz2_ml + eps2_ml*kz3_ml)');
    vf.set('ph_rt_ml', 'exp(-2*j*kz2_ml*tgap)');
    vf.set('rtot_ml',  '(r12_ml + r23_ml*ph_rt_ml)/(1 + r12_ml*r23_ml*ph_rt_ml)');
    vf.set('A2_dn_ml', '(1 + r12_ml)/(1 + r12_ml*r23_ml*ph_rt_ml)');
    vf.set('A2_up_ml', 'A2_dn_ml*r23_ml*ph_rt_ml');
    vf.set('A3_dn_ml', 'A2_dn_ml*(1 + r23_ml)*exp(-j*kz2_ml*tgap)');
    vf.set('ph_lat',   'exp(-j*ky_ml*y)');

    % Layer 1 (Air + Silver Cube: z >= 0)
    mod1.selection.create('sel_l1_bg', 'Union');
    mod1.selection('sel_l1_bg').set('input', {'sel_air_all', 'sel_cube'});
    v1 = mod1.variable.create('var_eb_l1'); v1.selection.named('sel_l1_bg');
    v1.set('Eb_ml_y', 'cos(theta_inc)*(exp(j*kz1_ml*z) - rtot_ml*exp(-j*kz1_ml*z))*ph_lat');
    v1.set('Eb_ml_z', 'sin(theta_inc)*(exp(j*kz1_ml*z) + rtot_ml*exp(-j*kz1_ml*z))*ph_lat');

    % Layer 2 (Dielectric Spacer: -tgap <= z < 0)
    v2 = mod1.variable.create('var_eb_l2'); v2.selection.named('sel_gap_all');
    v2.set('Eb_ml_y', '(kz2_ml*n1_ml/(emw.k0*eps2_ml))*(A2_dn_ml*exp(j*kz2_ml*z) - A2_up_ml*exp(-j*kz2_ml*z))*ph_lat');
    v2.set('Eb_ml_z', '(ky_ml*n1_ml/(emw.k0*eps2_ml))*(A2_dn_ml*exp(j*kz2_ml*z) + A2_up_ml*exp(-j*kz2_ml*z))*ph_lat');

    % Layer 3 (Gold Mirror: z < -tgap)
    v3 = mod1.variable.create('var_eb_l3'); v3.selection.named('sel_au_all');
    v3.set('Eb_ml_y', '(kz3_ml*n1_ml/(emw.k0*eps3_ml))*A3_dn_ml*exp(j*kz3_ml*(z + tgap))*ph_lat');
    v3.set('Eb_ml_z', '(ky_ml*n1_ml/(emw.k0*eps3_ml))*A3_dn_ml*exp(j*kz3_ml*(z + tgap))*ph_lat');
end
