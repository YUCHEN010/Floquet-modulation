% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   build_DolmenF_DualPML.m   [Figs. 4c, 11]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained 3D PURE-emw COMSOL 6.4 QNM model builder for the
%   silver dolmen resonator (lambdap = 150 nm, gamma = 0.0128*wp, top rod
%   128x50x20 nm, doublet 30x100x20 nm, gaps 30 nm) truncated by a Causal
%   Second-Order 3D Spherical Dual Lorentz-Drude PML.
%
%   ZERO WeakFormPDE, ZERO WeakContribution, ZERO built-in pml1, ZERO MAN 8.3!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [model, cfg] = build_DolmenF_DualPML(model_tag, opts)
    if nargin < 1 || isempty(model_tag), model_tag = 'FUSION_DolmenF_DualPML'; end
    if nargin < 2, opts = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12; mu0 = 4*pi*1e-7; c0 = 299792458.0;

    eps_inf   = 1.0;
    omegap_Ag = 2 * pi * c0 / 150e-9;
    gamma_Ag  = 0.0128 * omegap_Ag;
    omega0_Ag = 0.0;
    eps_b     = 1.0;
    nfactor   = sqrt(eps_inf) * omegap_Ag;

    try ModelUtil.remove(model_tag); catch, end
    model = ModelUtil.create(model_tag);
    model.label([model_tag '.mph']);

    model.param.set('lambdap_Ag',     '150 [nm]');
    model.param.set('omegap_Ag',      '2*pi*c_const/lambdap_Ag');
    model.param.set('gamma_Ag',       '0.0128*omegap_Ag');
    model.param.set('omega0_Ag',      '0 [rad/s]');
    model.param.set('epsiloninf_Ag',  '1');
    model.param.set('epsilonb',       '1');
    model.param.set('width_doublet',  '30 [nm]');
    model.param.set('length_doublet', '100 [nm]');
    model.param.set('width_gros',     '128 [nm]');
    model.param.set('length_gros',    '50 [nm]');
    model.param.set('epaisseur',      '20 [nm]');
    model.param.set('gap_gros',       '30 [nm]');
    model.param.set('gap_doublet',    '30 [nm]');
    model.param.set('rb',             '200 [nm]');
    model.param.set('tpml',           '230 [nm]');
    model.param.set('sym_factor',     '1');

    pml_opts = struct('kappa_max', 3.5, 'sigma_factor', 10.0, ...
                      'f_gam_pml_THz', 25000.0, 'f_0_pml_THz', 0.2, 'f_norm_THz', 500.0);
    if isfield(opts, 'kappa_max'),    pml_opts.kappa_max    = opts.kappa_max; end
    if isfield(opts, 'sigma_factor'), pml_opts.sigma_factor = opts.sigma_factor; end
    dual_pml_add_params(model, pml_opts);

    % 3D Dolmen geometry inside spherical air + spherical dual-LD PML
    mod1 = model.component.create('mod1', false);
    geom1 = mod1.geom.create('geom1', 3);
    geom1.geomRep('comsol');
    geom1.lengthUnit('m');

    b1 = geom1.create('blk1', 'Block');
    b1.set('pos', {'0' 'length_doublet/2+(gap_gros)/2' '0'}); b1.set('base', 'center');
    b1.set('size', {'width_gros' 'length_gros' 'epaisseur'}); b1.set('selresult', true);

    b2 = geom1.create('blk2', 'Block');
    b2.set('pos', {'(gap_doublet+width_doublet)/2' '-(length_gros+gap_gros)/2' '0'}); b2.set('base', 'center');
    b2.set('size', {'width_doublet' 'length_doublet' 'epaisseur'}); b2.set('selresult', true);

    b3 = geom1.create('blk3', 'Block');
    b3.set('pos', {'-(gap_doublet+width_doublet)/2' '-(length_gros+gap_gros)/2' '0'}); b3.set('base', 'center');
    b3.set('size', {'width_doublet' 'length_doublet' 'epaisseur'}); b3.set('selresult', true);

    sph_air = geom1.create('sph_air', 'Sphere');
    sph_air.set('r', 'rb'); sph_air.set('selresult', true);

    sph_pml = geom1.create('sph_pml', 'Sphere');
    sph_pml.set('r', 'rb + tpml'); sph_pml.set('layername', {'PML'});
    sph_pml.setIndex('layer', 'tpml', 0); sph_pml.set('selresult', true);
    geom1.run;

    % Robust named selections
    s_dol = mod1.selection.create('sel_dol', 'Union');
    s_dol.set('input', {'geom1_blk1_dom', 'geom1_blk2_dom', 'geom1_blk3_dom'});
    s_air = mod1.selection.create('sel_air', 'Difference');
    s_air.set('add', {'geom1_sph_air_dom'}); s_air.set('subtract', {'sel_dol'});
    s_pml = mod1.selection.create('sel_pml', 'Difference');
    s_pml.set('add', {'geom1_sph_pml_dom'}); s_pml.set('subtract', {'geom1_sph_air_dom'});

    % 1) Silver dolmen (pure Drude via conductivity in emw + exact Sauvan derivative)
    dual_pml_add_drude_material(mod1, 'dol', 'sel_dol', 'epsiloninf_Ag', 'omegap_Ag', 'omega0_Ag', 'gamma_Ag', true);

    % 2) Air gap
    va = mod1.variable.create('var_air'); va.selection.named('sel_air');
    va.set('d_weps_xx', 'epsilon0_const*epsilonb'); va.set('d_weps_yy', 'epsilon0_const*epsilonb'); va.set('d_weps_zz', 'epsilon0_const*epsilonb');
    va.set('d_weps_xy', '0'); va.set('d_weps_xz', '0'); va.set('d_weps_yz', '0');
    va.set('d_wmu_xx',  'mu0_const'); va.set('d_wmu_yy', 'mu0_const'); va.set('d_wmu_zz', 'mu0_const');
    va.set('d_wmu_xy',  '0'); va.set('d_wmu_xz', '0'); va.set('d_wmu_yz', '0');

    mat_air = mod1.material.create('mat_air', 'Common'); mat_air.selection.named('sel_air');
    mat_air.propertyGroup('def').set('relpermittivity', {'epsilonb' '0' '0' '0' 'epsilonb' '0' '0' '0' 'epsilonb'});
    mat_air.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    mat_air.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % 3) Causal 2nd-Order 3D Spherical Dual-LD PML
    dual_pml_add_spherical_3d(mod1, 'sel_pml', 'epsilonb', '1');

    % 4) Exact 3D Sauvan Dual-Dispersive Norm
    dual_pml_add_sauvan_norm_3d(mod1, 'sel_pml');

    % 5) Pure-emw 3D Physics (ZERO WeakFormPDE!)
    emw = mod1.physics.create('emw', 'ElectromagneticWaves', 'geom1');
    emw.prop('MeshControl').set('SizeControlParameter', 'UserDefined');
    emw.prop('AnalysisMethodology').set('MethodologyOptions', 'Robust');

    % 6) 3D Mesh (exact reference resolution: extremely fine dolmen bars + fine air + swept spherical dual-LD PML)
    mesh1 = mod1.mesh.create('mesh1');
    mesh1.feature('size').set('custom', 'off'); mesh1.feature('size').set('hauto', 3);

    ft1 = mesh1.create('ftet1', 'FreeTet'); ft1.selection.named('sel_dol');
    sz1 = ft1.create('size1', 'Size');
    sz1.set('custom', 'off'); sz1.set('hauto', 1);

    ft2 = mesh1.create('ftet2', 'FreeTet'); ft2.selection.named('sel_air');
    sz2 = ft2.create('size1', 'Size'); sz2.set('custom', 'off'); sz2.set('hauto', 3);

    sw1 = mesh1.create('swe1', 'Sweep'); sw1.selection.named('sel_pml');
    sw1.set('facemethod', 'quadlegacy52a');
    dis1 = sw1.create('dis1', 'Distribution'); dis1.set('numelem', 6);
    mesh1.run;

    % 7) Native arpacknonlinear eigenfrequency study (targeted on dolmen Fano triplet ~0.212+0.010i*wp)
    shift_THz = get_opt(opts, 'shift_THz', (0.212 + 0.010i) * nfactor / (2*pi*1e12));
    neigs     = get_opt(opts, 'neigs', 6);
    dual_pml_setup_study(model, struct('neigs', neigs, 'shift_THz', shift_THz, 'scaling_THz', 120.0, 'expdegnep', 4));

    cfg = struct();
    cfg.sel_scat   = 'sel_dol';
    cfg.sym_factor = 1;
    cfg.Phy = struct('epsilon0', eps0, 'mu0', mu0, 'c', c0);
    cfg.Mat = struct('eps_inf', eps_inf, 'omegap_Ag', omegap_Ag, 'omega0_Ag', omega0_Ag, ...
                     'gamma', gamma_Ag, 'eps_b', eps_b, 'nfactor', nfactor, 'lambdap_Ag', 150e-9);
    cfg.w_min = 0.12 * nfactor; cfg.w_max = 0.35 * nfactor;
    cfg.map_plane = 'XY'; cfg.map_range = 100e-9; cfg.map_npts = 200; cfg.map_abs_coords = false;
    cfg.mph_path = save_comsol_model(model, model_tag, opts);
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
