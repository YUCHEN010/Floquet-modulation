% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   build_BowtieF_DualPML.m   [Figs. 4b, 10]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained 3D Octant-Symmetry PURE-emw COMSOL 6.4 QNM model
%   builder for the silver bowtie nanoantenna (L = 70 nm, H = 20 nm,
%   Gap = 15 nm, rcorner = 8 nm, sym_factor = 8) truncated by a Causal
%   Second-Order 3D Spherical Dual Lorentz-Drude PML.
%
%   ZERO WeakFormPDE, ZERO WeakContribution, ZERO built-in pml1, ZERO MAN 8.3!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [model, cfg] = build_BowtieF_DualPML(model_tag, opts)
    if nargin < 1 || isempty(model_tag), model_tag = 'FUSION_BowtieF_DualPML'; end
    if nargin < 2, opts = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12; mu0 = 4*pi*1e-7; c0 = 299792458.0;

    eps_inf   = 1.0;
    omegap_Ag = 1.3659e16;
    gamma_Ag  = 0.0023 * 1.3659e16;
    omega0_Ag = 0.0;
    eps_b     = 1.0;
    nfactor   = sqrt(eps_inf) * omegap_Ag;

    try ModelUtil.remove(model_tag); catch, end
    model = ModelUtil.create(model_tag);
    model.label([model_tag '.mph']);

    model.param.set('omegap_Ag',     '1.3659e16 [rad/s]');
    model.param.set('gamma_Ag',      '0.0023*1.3659e16 [rad/s]');
    model.param.set('omega0_Ag',     '0 [rad/s]');
    model.param.set('epsiloninf_Ag', '1');
    model.param.set('epsilonb',      '1');
    model.param.set('Lbowtie',       '70 [nm]');
    model.param.set('Hbowtie',       '20 [nm]');
    model.param.set('Gap',           '15 [nm]');
    model.param.set('rcorner',       '8 [nm]');
    model.param.set('rair',          '4 [nm]');
    model.param.set('rb',            '100 [nm]');
    model.param.set('tpml',          '80 [nm]');
    model.param.set('sym_factor',    '8');

    pml_opts = struct('kappa_max', 3.5, 'sigma_factor', 12.0, ...
                      'f_gam_pml_THz', 25000.0, 'f_0_pml_THz', 0.2, 'f_norm_THz', 1000.0);
    if isfield(opts, 'kappa_max'),    pml_opts.kappa_max    = opts.kappa_max; end
    if isfield(opts, 'sigma_factor'), pml_opts.sigma_factor = opts.sigma_factor; end
    dual_pml_add_params(model, pml_opts);

    % Exact rounded-corner octant Bowtie geometry (identical dimensions to Manuscript Fig. 4b/10)
    mod1 = model.component.create('mod1', false);
    geom1 = mod1.geom.create('geom1', 3);
    geom1.geomRep('comsol');
    geom1.lengthUnit('m');

    wp1 = geom1.create('wp1', 'WorkPlane');
    wp1.set('quickplane', 'zx');
    wp1.geom.create('c2', 'Circle');
    wp1.geom.feature('c2').set('pos', {'Hbowtie/2-rcorner' 'Gap/2+rcorner*2'});
    wp1.geom.feature('c2').set('r', 'rcorner+rair'); wp1.geom.feature('c2').set('angle', 90);
    wp1.geom.create('c1', 'Circle');
    wp1.geom.feature('c1').set('pos', {'Hbowtie/2-rcorner' 'Gap/2+rcorner*2'});
    wp1.geom.feature('c1').set('r', 'rcorner'); wp1.geom.feature('c1').set('angle', 90);
    wp1.geom.create('dif1', 'Difference');
    wp1.geom.feature('dif1').selection('input').set({'c2'});
    wp1.geom.feature('dif1').selection('input2').set({'c1'});
    wp1.geom.create('c3', 'Circle');
    wp1.geom.feature('c3').set('pos', {'Hbowtie/2-rcorner' 'Gap/2+rcorner*2'});
    wp1.geom.feature('c3').set('r', 'rcorner'); wp1.geom.feature('c3').set('angle', 90);

    rev1 = geom1.create('rev1', 'Revolve');
    rev1.set('angle2', 120); rev1.set('axistype', '3d');
    rev1.set('pos3', {'Gap/2+rcorner*2' '0' '0'}); rev1.set('axis3', [0 0 1]);
    rev1.selection('input').set({'wp1'});

    rot1 = geom1.create('rot1', 'Rotate');
    rot1.set('rot', -240); rot1.set('pos', {'Gap/2+rcorner*2' '0' '0'});
    rot1.selection('input').set({'rev1'});

    mir1 = geom1.create('mir1', 'Mirror');
    mir1.set('keep', true); mir1.set('pos', {'Gap/2+Lbowtie/4*sqrt(3)' 'Lbowtie/4' '0'});
    mir1.set('axis', {'sqrt(3)/2' '1/2' '0'}); mir1.selection('input').set({'rot1'});

    mir2 = geom1.create('mir2', 'Mirror');
    mir2.set('keep', true); mir2.set('pos', {'Gap/2+Lbowtie/4*sqrt(3)' '-Lbowtie/4' '0'});
    mir2.set('axis', {'sqrt(3)/2' '-1/2' '0'}); mir2.selection('input').set({'rot1'});

    ext1 = geom1.create('ext1', 'Extrude');
    ext1.set('extrudefrom', 'faces'); ext1.set('inputhandling', 'keep');
    ext1.setIndex('distance', 'Lbowtie-rcorner*sqrt(3)*2', 0);
    ext1.selection('inputface').set('rot1(1)', 5); ext1.selection('inputface').set('rot1(2)', 4);

    ext2 = geom1.create('ext2', 'Extrude');
    ext2.set('extrudefrom', 'faces'); ext2.set('inputhandling', 'keep');
    ext2.setIndex('distance', 'Lbowtie-rcorner*sqrt(3)*2', 0);
    ext2.selection('inputface').set('rot1(1)', 1); ext2.selection('inputface').set('rot1(2)', 1);

    ext3 = geom1.create('ext3', 'Extrude');
    ext3.set('extrudefrom', 'faces'); ext3.set('inputhandling', 'keep');
    ext3.setIndex('distance', 'Lbowtie-rcorner*sqrt(3)*2', 0);
    ext3.selection('inputface').set('mir1(1)', 1); ext3.selection('inputface').set('mir1(2)', 1);

    wp2 = geom1.create('wp2', 'WorkPlane');
    wp2.set('quickz', 'Hbowtie/2+rair');
    wp2.geom.create('pol1', 'Polygon');
    wp2.geom.feature('pol1').set('x', 'Gap/2+rcorner*2 Gap/2+rcorner*2+(Lbowtie-rcorner*sqrt(3)*2)*sqrt(3)/2 Gap/2+rcorner*2+(Lbowtie-rcorner*sqrt(3)*2)*sqrt(3)/2');
    wp2.geom.feature('pol1').set('y', '0 (Lbowtie-rcorner*sqrt(3)*2)/2 -(Lbowtie-rcorner*sqrt(3)*2)/2');

    ext4 = geom1.create('ext4', 'Extrude');
    ext4.setIndex('distance', '-rair', 0); ext4.selection('input').set({'wp2'});

    ext5 = geom1.create('ext5', 'Extrude');
    ext5.set('extrudefrom', 'faces'); ext5.set('inputhandling', 'keep');
    ext5.setIndex('distance', 'rcorner', 0); ext5.selection('inputface').set('ext4(1)', 3);

    ext6 = geom1.create('ext6', 'Extrude');
    ext6.set('extrudefrom', 'faces'); ext6.set('inputhandling', 'keep');
    ext6.setIndex('distance', 'Hbowtie/2-rcorner', 0);
    ext6.selection('inputface').set({'ext5(1)' 'ext2(2)' 'ext2(1)' ...
        'mir2(1)' 'mir2(2)' 'ext3(1)' 'ext3(2)' 'mir1(2)' 'mir1(1)' ...
        'ext1(2)' 'ext1(1)' 'rot1(2)' 'rot1(1)'}, [3 3; 2 2; 2 2; 2 8; 2 5;...
        6 6; 3 3; 2 5; 2 8; 2 2; 2 2; 2 5; 2 8]);

    uni2 = geom1.create('uni2', 'Union'); uni2.set('intbnd', false);
    uni2.selection('input').set({'ext1(2)' 'ext2(2)' 'ext3(2)' 'ext5' ...
        'ext6(1)' 'ext6(10)' 'ext6(12)' 'ext6(2)' 'ext6(5)' 'ext6(7)' ...
        'ext6(8)' 'mir1(2)' 'mir2(2)' 'rot1(2)'});

    uni3 = geom1.create('uni3', 'Union'); uni3.set('intbnd', false);
    uni3.selection('input').set({'ext1(1)' 'ext2(1)' 'ext3(1)' 'ext4' ...
        'ext6(11)' 'ext6(13)' 'ext6(3)' 'ext6(4)' 'ext6(6)' 'ext6(9)' ...
        'mir1(1)' 'mir2(1)' 'rot1(1)'});

    sph1 = geom1.create('sph1', 'Sphere');
    sph1.set('layername', {'Layer 1'}); sph1.setIndex('layer', 'tpml', 0); sph1.set('r', 'rb+tpml');

    uni1 = geom1.create('uni1', 'Union'); uni1.selection('input').set({'sph1' 'uni2' 'uni3'});
    blk1 = geom1.create('blk1', 'Block'); blk1.set('size', {'4*rb' '4*rb' '4*rb'});
    int1 = geom1.create('int1', 'Intersection'); int1.selection('input').set({'blk1' 'uni1'});
    geom1.run;

    % Domain & symmetry boundary selections (identical entity IDs to original Bowtie geometry)
    sel_pml = mod1.selection.create('sel_pml', 'Explicit'); sel_pml.set([2]);       sel_pml.label('PML');
    sel_air = mod1.selection.create('sel_air', 'Explicit'); sel_air.set([1 3]);     sel_air.label('Air');
    sel_bow = mod1.selection.create('sel_bow', 'Explicit'); sel_bow.set([4]);       sel_bow.label('Silver bowtie');

    sel_y0 = mod1.selection.create('sel_y0', 'Explicit'); sel_y0.geom('geom1', 2); sel_y0.set([2 5 9 14]);
    sel_z0 = mod1.selection.create('sel_z0', 'Explicit'); sel_z0.geom('geom1', 2); sel_z0.set([3 8 11 15 18 21 23 27 30 32 35 39 42]);

    % 1) Silver bowtie (pure Drude via conductivity in emw + exact Sauvan derivative)
    dual_pml_add_drude_material(mod1, 'bow', 'sel_bow', 'epsiloninf_Ag', 'omegap_Ag', 'omega0_Ag', 'gamma_Ag', true);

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

    % 5) Pure-emw 3D Physics (x=0 PEC default, y=0 PMC, z=0 PMC; ZERO WeakFormPDE!)
    emw = mod1.physics.create('emw', 'ElectromagneticWaves', 'geom1');
    emw.prop('MeshControl').set('SizeControlParameter', 'UserDefined');
    emw.prop('AnalysisMethodology').set('MethodologyOptions', 'Robust');
    emw.create('pmc1', 'PerfectMagneticConductor', 2); emw.feature('pmc1').selection.named('sel_y0');
    emw.create('pmc2', 'PerfectMagneticConductor', 2); emw.feature('pmc2').selection.named('sel_z0');

    % 6) High-quality 3D Mesh (exact fine curved-corner mesh matching reference Bowtie + swept air shell + swept spherical PML)
    mesh1 = mod1.mesh.create('mesh1');
    mesh1.feature('size').set('custom', 'off'); mesh1.feature('size').set('hauto', 3);

    ftri1 = mesh1.create('ftri1', 'FreeTri');
    ftri1.selection.set([16]);
    ftri1.create('size1', 'Size');
    ftri1.feature('size1').set('custom', 'on');
    ftri1.feature('size1').set('hmax', 'rcorner/3'); ftri1.feature('size1').set('hmaxactive', true);
    ftri1.feature('size1').set('hmin', 'rcorner/5'); ftri1.feature('size1').set('hminactive', true);

    map1 = mesh1.create('map1', 'Map');
    map1.selection.set([13 20 22]);
    map1.create('dis1', 'Distribution'); map1.feature('dis1').selection.set([31]); map1.feature('dis1').set('numelem', 8);
    map1.create('dis2', 'Distribution'); map1.feature('dis2').selection.set([27]); map1.feature('dis2').set('numelem', 1);

    ftri2 = mesh1.create('ftri2', 'FreeTri');
    ftri2.selection.set([31 36]);
    ftri2.create('size1', 'Size');
    ftri2.feature('size1').set('custom', 'on');
    ftri2.feature('size1').set('hmax', 'rcorner/3'); ftri2.feature('size1').set('hmaxactive', true);
    ftri2.feature('size1').set('hmin', 'rcorner/5'); ftri2.feature('size1').set('hminactive', true);

    map2 = mesh1.create('map2', 'Map');
    map2.selection.set([29 33 38 41]);
    map2.create('dis1', 'Distribution'); map2.feature('dis1').selection.set([70]); map2.feature('dis1').set('numelem', 6);
    map2.create('dis2', 'Distribution'); map2.feature('dis2').selection.set([71]); map2.feature('dis2').set('numelem', 1);

    conv1 = mesh1.create('conv1', 'Convert');
    conv1.selection.geom('geom1', 2);
    conv1.selection.set([13 20 22 29 33 38 41]);

    ft1 = mesh1.create('ftet1', 'FreeTet');
    ft1.selection.geom('geom1', 3);
    ft1.selection.set([4]);
    sz1 = ft1.create('size1', 'Size');
    sz1.set('custom', 'on');
    sz1.set('hmax', 'rcorner/3'); sz1.set('hmaxactive', true);
    sz1.set('hmin', 'rcorner/5'); sz1.set('hminactive', true);

    sw2 = mesh1.create('swe2', 'Sweep');
    sw2.selection.geom('geom1', 3);
    sw2.selection.set([3]);
    sw2.set('facemethod', 'quadlegacy52a');

    ft2 = mesh1.create('ftet2', 'FreeTet');
    ft2.selection.geom('geom1', 3);
    ft2.selection.set([1]);
    sz2 = ft2.create('size1', 'Size');
    sz2.set('custom', 'off'); sz2.set('hauto', 3);

    sw1 = mesh1.create('swe1', 'Sweep');
    sw1.selection.set([2]);
    sw1.set('facemethod', 'quadlegacy52a');
    dis1 = sw1.create('dis1', 'Distribution'); dis1.set('numelem', 4);
    mesh1.run;

    % 7) Native arpacknonlinear eigenfrequency study (centered on bowtie spectrum ~0.45*wp)
    shift_THz = get_opt(opts, 'shift_THz', 0.45 * nfactor / (2*pi*1e12));
    neigs     = get_opt(opts, 'neigs', 40);
    dual_pml_setup_study(model, struct('neigs', neigs, 'shift_THz', shift_THz, 'scaling_THz', 220.0, 'expdegnep', 4));

    cfg = struct();
    cfg.sel_scat   = 'sel_bow';
    cfg.sym_factor = 8;
    cfg.Phy = struct('epsilon0', eps0, 'mu0', mu0, 'c', c0);
    cfg.Mat = struct('eps_inf', eps_inf, 'omegap_Ag', omegap_Ag, 'omega0_Ag', omega0_Ag, ...
                     'gamma', gamma_Ag, 'eps_b', eps_b, 'nfactor', nfactor, 'lambdap_Ag', 2*pi*c0/omegap_Ag);
    cfg.w_min = 0.20 * nfactor; cfg.w_max = 0.72 * nfactor;
    cfg.map_plane = 'XY'; cfg.map_range = 100e-9; cfg.map_npts = 200; cfg.map_abs_coords = true;
    cfg.mph_path = save_comsol_model(model, model_tag, opts);
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
