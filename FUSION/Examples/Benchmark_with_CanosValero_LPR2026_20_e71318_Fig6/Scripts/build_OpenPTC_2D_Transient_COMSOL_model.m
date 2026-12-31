% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Canos Valero et al. LPR 2026)
% MODULE:   build_OpenPTC_2D_Transient_COMSOL_model.m
% -------------------------------------------------------------------------
% REFERENCE:
%   A. Canos Valero, S. Gladyshev, D. Globosits, S. Rotter, E. A. Muljarov,
%   and T. Weiss, "Revealing the Resonant Physics of Open Photonic Time
%   Crystals", Laser & Photonics Reviews 20, e71318 (2026), Fig. 6(c,d) &
%   Section 4.4.2.  DOI: https://doi.org/10.1002/lpor.71318
%
% DESCRIPTION:
%   Pure-MATLAB LiveLink builder that programmatically constructs the entire
%   2D COMSOL Multiphysics full-wave transient (ewte: Electromagnetic Waves,
%   Time Explicit — 4th-order Discontinuous Galerkin Time-Domain / DGTD)
%   benchmark model on demand, replacing ~1.5 GB of binary .mph files!
%
%   EXACT TIME-VARYING MAXWELL FORMULATION IN COMSOL ewte:
%     curl(H) = dD/dt = d[eps0 * eps(t) * E]/dt
%             = eps0 * eps(t) * dE/dt + [eps0 * dot(eps)(t)] * E
%   where eps(t) = eps_u + eps_mod * sin(Omega*t + phi_mod). The extra
%   time-derivative current is implemented rigorously via an effective
%   time-varying conductivity:
%     sigma_eff(t) = epsilon0_const * eps_mod * Omega * cos(Omega*t + phi_mod).
%
% INPUT PARAMETERS:
%   eps_val   : [1]    Permittivity modulation amplitude (0, 0.472, or 1.0).
%   f_res_THz : [THz]  Incident carrier frequency Re(f_alpha) (default 424.23 THz).
%   t_end_fs  : [fs]   Transient simulation stop time (default 115 fs).
%   dt_out_fs : [fs]   Output sampling interval (default 0.15 fs, ~16 pts/cycle).
%   modelTag  : [char] Optional COMSOL ModelUtil tag.
%
% KEY INTERNAL MODEL PARAMETERS:
%   eps_u     : [1]    Static cavity relative permittivity (16).
%   Omega     : [rad/s] Parametric pumping frequency = 2 * omega0.
%   phi0      : [rad]  Incident plane-wave phase (pi/2).
%   phi_mod   : [rad]  Modulation phase matching gain quadrature (pi).
%   R_air     : [nm]   Physical air circle radius (800 nm, Section 4.4.2).
%   d_abl     : [nm]   Cylindrical Absorbing Layer thickness (200 nm).
%   shapeorder: [int]  4th-order quartic DG elements (near-zero numerical loss).
%   hmax      : [nm]   FreeTri mesh sizes: cavity 55 nm (~13 nodal pts/lambda_cav),
%                      air 125 nm, absorbing layer 135 nm.
%
% OUTPUTS:
%   model     : COMSOL Java model object (meshed with Transient study ready to run).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function model = build_OpenPTC_2D_Transient_COMSOL_model(eps_val, f_res_THz, t_end_fs, dt_out_fs, modelTag, opts)
    if nargin < 1 || isempty(eps_val),   eps_val   = 0.0;    end
    if nargin < 2 || isempty(f_res_THz), f_res_THz = 424.23; end
    if nargin < 3 || isempty(t_end_fs),  t_end_fs  = 115;    end
    if nargin < 4 || isempty(dt_out_fs), dt_out_fs = 0.15;   end
    if nargin < 5 || isempty(modelTag)
        modelTag = sprintf('OpenPTC_2D_ewte_eps%.3g', eps_val);
        modelTag = strrep(modelTag, '.', 'p');
    end
    if nargin < 6 || isempty(opts),      opts      = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    %% Step 1: Create Fresh COMSOL Model & Register Global Physical Parameters
    try ModelUtil.remove(modelTag); catch, end
    model = ModelUtil.create(modelTag);
    model.label([modelTag '.mph']);

    model.param.set('eps_u',   '16',                              'Static permittivity of cavity');
    model.param.set('eps_mod', sprintf('%.6g', eps_val),          'Modulation amplitude');
    model.param.set('f0',      sprintf('%.6f [THz]', f_res_THz),  'Incident wave frequency Re(f_alpha)');
    model.param.set('omega0',  '2*pi*f0',                         'Incident angular frequency');
    model.param.set('Omega',   '2*omega0',                        'Modulation angular frequency 2*Re(omega_alpha)');
    model.param.set('k0',      'omega0/c_const',                  'Vacuum wavenumber');
    model.param.set('Z0',      'sqrt(mu0_const/epsilon0_const)',  'Vacuum wave impedance');
    model.param.set('E0',      '1 [V/m]',                         'Incident electric field amplitude');
    model.param.set('phi0',    'pi/2',                            'Incident wave initial phase');
    model.param.set('phi_mod', 'pi',                              'Modulation phase (gain-like quadrature)');
    model.param.set('R_air',   '800 [nm]',                        'Inner physical air domain radius');
    model.param.set('d_abl',   '200 [nm]',                        'Cylindrical absorbing layer thickness');

    %% Step 2: Build 2D Geometry in nm (Cavity + 800 nm Air Circle + 200 nm ABL Ring)
    comp1 = model.component.create('comp1', true);
    geom1 = comp1.geom.create('geom1', 2);
    geom1.lengthUnit('nm');

    c_abl = geom1.create('c_abl', 'Circle');
    c_abl.set('r', 'R_air + d_abl');
    c_abl.set('pos', {'0', '0'});
    c_abl.set('layername', {'ABL'});
    c_abl.set('layer', {'200'});
    c_abl.set('selresult', true);

    c_air = geom1.create('c_air', 'Circle');
    c_air.set('r', 'R_air');
    c_air.set('pos', {'0', '0'});
    c_air.set('selresult', true);

    % Complex-shaped subwavelength 2D dielectric cavity (exact Table S1 vertices in nm)
    ic1 = geom1.create('ic1', 'InterpolationCurve');
    ic1.set('type', 'solid');
    ic1.set('source', 'table');
    ic1.set('table', { ...
        '0',    '130'; ...
        '-200', '100'; ...
        '-100', '-130'; ...
        '200',  '-47.503' ...
    });
    ic1.set('selresult', true);
    geom1.run;

    % Named selections for Cavity, Air, and Cylindrical Absorbing Layer
    sel_cav = comp1.selection.create('sel_cav', 'Union');
    sel_cav.label('Cavity');
    sel_cav.set('input', {'geom1_ic1_dom'});

    sel_air = comp1.selection.create('sel_air', 'Difference');
    sel_air.label('Air');
    sel_air.set('add', {'geom1_c_air_dom'});
    sel_air.set('subtract', {'geom1_ic1_dom'});

    sel_abl = comp1.selection.create('sel_abl', 'Difference');
    sel_abl.label('Absorbing Layer');
    sel_abl.set('add', {'geom1_c_abl_dom'});
    sel_abl.set('subtract', {'geom1_c_air_dom'});

    %% Step 3: Cylindrical Absorbing Layer & Time-Explicit DGTD Physics (ewte)
    abl1 = comp1.coordSystem.create('abl1', 'AbsorbingLayer');
    abl1.label('Cylindrical Absorbing Layer');
    abl1.selection.named('sel_abl');
    abl1.set('ScalingType', 'Cylindrical');

    ewte = comp1.physics.create('ewte', 'ElectromagneticWavesTimeExplicit', 'geom1');
    ewte.prop('Components').set('solveFor', 'Hinplane'); % TM polarization: Ez out-of-plane, (Hx,Hy) in-plane
    ewte.prop('ShapeProperty').set('shapeorder', '4');   % 4th-order quartic DG (minimal numerical dissipation)

    % Background air + absorbing layer (eps_r = 1, mu_r = 1, sigma = 0)
    weqs1 = ewte.feature('weqs1');
    weqs1.set('epsilonr_mat', 'userdef');
    weqs1.set('epsilonr', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    weqs1.set('mur_mat', 'userdef');
    weqs1.set('mur', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    weqs1.set('sigma_mat', 'userdef');
    weqs1.set('sigma', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % Time-modulated dielectric cavity: eps(t) + effective conductivity sigma_eff(t) = eps0*d(eps)/dt
    weqs2 = ewte.create('weqs2', 'WaveEquations', 2);
    weqs2.label('Time-Modulated Cavity');
    weqs2.selection.named('sel_cav');
    weqs2.set('epsilonr_mat', 'userdef');
    eps_expr = 'eps_u + eps_mod*sin(Omega*t + phi_mod)';
    weqs2.set('epsilonr', {eps_expr '0' '0' '0' eps_expr '0' '0' '0' eps_expr});
    weqs2.set('mur_mat', 'userdef');
    weqs2.set('mur', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    weqs2.set('sigma_mat', 'userdef');
    sig_expr = 'epsilon0_const*eps_mod*Omega*cos(Omega*t + phi_mod)';
    weqs2.set('sigma', {sig_expr '0' '0' '0' sig_expr '0' '0' '0' sig_expr});

    % TF/SF Background Field plane-wave injection inside 800 nm air+cavity circle (excluding ABL)
    bgf1 = ewte.create('bgf1', 'BackgroundField', 2);
    bgf1.label('Incident Plane Wave (+x, Ez)');
    bgf1.selection.named('geom1_c_air_dom');
    bgf1.set('WaveType', 'userdef');
    bgf1.set('Eb', {'0', '0', 'E0*cos(k0*x - omega0*t + phi0)'});
    bgf1.set('Hb', {'0', '-(E0/Z0)*cos(k0*x - omega0*t + phi0)', '0'});

    %% Step 4: Controlled 4th-Order DG Triangular Mesh (nm)
    mesh1 = comp1.mesh.create('mesh1');
    sz_glob = mesh1.feature('size');
    sz_glob.set('custom', 'on');
    sz_glob.set('hmax', '135');
    sz_glob.set('hmin', '25');
    sz_glob.set('hcurve', '0.6');
    ftri1 = mesh1.create('ftri1', 'FreeTri');

    sz_cav = ftri1.create('sz_cav', 'Size');
    sz_cav.selection.geom('geom1', 2);
    sz_cav.selection.named('sel_cav');
    sz_cav.set('custom', 'on');
    sz_cav.set('hmaxactive', true); sz_cav.set('hmax', '55');
    sz_cav.set('hminactive', true); sz_cav.set('hmin', '25');

    sz_air = ftri1.create('sz_air', 'Size');
    sz_air.selection.geom('geom1', 2);
    sz_air.selection.named('sel_air');
    sz_air.set('custom', 'on');
    sz_air.set('hmaxactive', true); sz_air.set('hmax', '125');
    sz_air.set('hminactive', true); sz_air.set('hmin', '40');

    sz_abl = ftri1.create('sz_abl', 'Size');
    sz_abl.selection.geom('geom1', 2);
    sz_abl.selection.named('sel_abl');
    sz_abl.set('custom', 'on');
    sz_abl.set('hmaxactive', true); sz_abl.set('hmax', '135');
    sz_abl.set('hminactive', true); sz_abl.set('hmin', '50');
    mesh1.run;

    %% Step 5: Configure Explicit Time-Dependent Study (0 .. t_end_fs in steps of dt_out_fs)
    std1  = model.study.create('std1');
    time1 = std1.create('time', 'Transient');
    time1.set('tunit', 'fs');
    time1.set('tlist', sprintf('range(0, %.4g, %.4g)', dt_out_fs, t_end_fs));

    save_comsol_model(model, modelTag, opts);
end
