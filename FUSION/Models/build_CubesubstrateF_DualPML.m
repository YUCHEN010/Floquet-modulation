% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   build_CubesubstrateF_DualPML.m   [Figs. 5, 12]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained 3D PURE-emw COMSOL 6.4 QNM model builder for the
%   silver nanocube (L = 65 nm, r_corner = 4 nm, Drude Ag) resting on an
%   8 nm dielectric spacer (eps_gap = 2.25) and an 80 nm two-pole
%   Lorentz-Drude gold mirror, truncated by a Causal Second-Order 3D
%   Cylindrical + Top-Vertical Dual Lorentz-Drude PML (applied seamlessly
%   across Air, Dielectric Spacer, and 2-Pole Gold Mirror strata!).
%
%   ZERO WeakFormPDE, ZERO WeakContribution, ZERO built-in pml1, ZERO MAN 8.3!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [model, cfg] = build_CubesubstrateF_DualPML(model_tag, opts)
    if nargin < 1 || isempty(model_tag), model_tag = 'FUSION_CubesubstrateF_DualPML'; end
    if nargin < 2, opts = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12; mu0 = 4*pi*1e-7; c0 = 299792458.0;

    eps_inf_Ag = 1.0;
    omegap_Ag  = 1.3659e16;
    gamma_Ag   = 0.0023 * omegap_Ag;
    omega0_Ag  = 0.0;
    nfactor    = sqrt(eps_inf_Ag) * omegap_Ag;

    try ModelUtil.remove(model_tag); catch, end
    model = ModelUtil.create(model_tag);
    model.label([model_tag '.mph']);

    % Exact material & geometry parameters (identical to Manuscript Figs. 5 & 12)
    model.param.set('omegap_Ag',     '1.3659e16 [rad/s]');
    model.param.set('gamma_Ag',      '0.0023*omegap_Ag');
    model.param.set('omega0_Ag',     '0 [rad/s]');
    model.param.set('epsiloninf_Ag', '1');

    model.param.set('omegap_Au_1',   '5.37e15 [rad/s]');
    model.param.set('gamma_Au_1',    '6.22e13 [rad/s]');
    model.param.set('omega0_Au_1',   '0 [rad/s]');
    model.param.set('omegap_Au_2',   '2.26e15 [rad/s]');
    model.param.set('gamma_Au_2',    '1.33e15 [rad/s]');
    model.param.set('omega0_Au_2',   '4.57e15 [rad/s]');
    model.param.set('epsiloninf_Au', '6');

    model.param.set('epsilongap',    '2.25');
    model.param.set('epsilonb',      '1');
    model.param.set('Lcube',         '65 [nm]');
    model.param.set('tgap',          '8 [nm]');
    model.param.set('r_corner',      '4 [nm]');
    model.param.set('rb',            '100 [nm]');
    model.param.set('hb',            '200 [nm]');
    model.param.set('tAu',           '80 [nm]');
    model.param.set('tpml',          '100 [nm]');
    model.param.set('z_air_top',     'hb - tgap - tAu');
    model.param.set('sym_factor',    '1');

    pml_opts = struct('kappa_max', 3.0, 'sigma_factor', 8.0, ...
                      'f_gam_pml_THz', 5000.0, 'f_0_pml_THz', 10.0, 'f_norm_THz', 500.0);
    if isfield(opts, 'kappa_max'),    pml_opts.kappa_max    = opts.kappa_max; end
    if isfield(opts, 'sigma_factor'), pml_opts.sigma_factor = opts.sigma_factor; end
    dual_pml_add_params(model, pml_opts);

    % 3D Rounded Silver Cube + 3-Layer Cylindrical Stack (Gold, Spacer, Air + Radial/Top PML)
    mod1 = model.component.create('mod1', false);
    geom1 = mod1.geom.create('geom1', 3);
    geom1.geomRep('comsol');
    geom1.lengthUnit('m');

    % Rounded silver cube sitting at z in [0, Lcube]
    b1 = geom1.create('blk1', 'Block');
    b1.set('pos', {'Lcube/2' 'Lcube/2' 'Lcube'}); b1.set('base', 'center');
    b1.set('size', {'r_corner*2' 'r_corner*2' 'r_corner*2'});
    s1 = geom1.create('sph1', 'Sphere');
    s1.set('pos', {'Lcube/2-r_corner' 'Lcube/2-r_corner' 'Lcube-r_corner'}); s1.set('r', 'r_corner');
    i1 = geom1.create('int1', 'Intersection'); i1.selection('input').set({'blk1' 'sph1'});
    m1 = geom1.create('mir1', 'Mirror'); m1.set('keep', true); m1.set('axis', [1 0 0]); m1.selection('input').set({'int1'});
    e1 = geom1.create('ext1', 'Extrude'); e1.setIndex('distance', 'Lcube-2*r_corner', 0); e1.selection('inputface').set('mir1(1)', 1);
    m2 = geom1.create('mir2', 'Mirror'); m2.set('keep', true); m2.set('axis', [0 1 0]); m2.selection('input').set({'int1' 'ext1'});
    e2 = geom1.create('ext2', 'Extrude'); e2.setIndex('distance', 'Lcube-2*r_corner', 0);
    e2.selection('inputface').set('int1(1)', 2); e2.selection('inputface').set('ext1(1)', [1 5]);
    m3 = geom1.create('mir3', 'Mirror'); m3.set('keep', true); m3.set('pos', {'0' '0' 'Lcube/2'}); m3.set('axis', [0 0 1]);
    m3.selection('input').set({'mir2(1)' 'mir2(2)' 'ext2(1)' 'ext2(2)'});
    e3 = geom1.create('ext3', 'Extrude'); e3.setIndex('distance', 'Lcube-r_corner*2', 0);
    e3.selection('inputface').set('mir3(4)', [1 5 9 13]); e3.selection('inputface').set('mir3(2)', [2 6]);
    e3.selection('inputface').set('mir3(1)', 3); e3.selection('inputface').set('mir3(3)', [3 7]);
    u1 = geom1.create('uni1', 'Union'); u1.set('intbnd', false); u1.selection('input').set({'ext2' 'ext3' 'mir2'});
    u1.set('selresult', true);

    % Dielectric gap & cylindrical background + PML
    c1 = geom1.create('cyl1', 'Cylinder');
    c1.set('pos', {'0' '0' '-tgap'}); c1.set('r', 'rb+tpml'); c1.set('h', 'tgap');
    c1.set('selresult', true);

    c2 = geom1.create('cyl2', 'Cylinder');
    c2.set('pos', {'0' '0' '-tgap-tAu'}); c2.set('layername', {'Layer 1'});
    c2.setIndex('layer', 'tpml', 0); c2.set('layertop', true);
    c2.set('r', 'rb+tpml'); c2.set('h', 'hb+tpml');
    c2.set('selresult', true);

    u2 = geom1.create('uni2', 'Union'); u2.selection('input').set({'uni1' 'cyl1' 'cyl2'});
    geom1.run;

    % Exact domain selections (matching original CubesubstrateF entity layout cleanly)
    sel_cube    = mod1.selection.create('sel_cube',    'Explicit'); sel_cube.set([13]);
    sel_au_all  = mod1.selection.create('sel_au_all',  'Explicit'); sel_au_all.set([1 2 9 14 18]);
    sel_gap_all = mod1.selection.create('sel_gap_all', 'Explicit'); sel_gap_all.set([3 4 10 15 19]);
    sel_air_all = mod1.selection.create('sel_air_all', 'Explicit'); sel_air_all.set([5 6 7 8 11 12 16 17 20 21]);
    sel_pml     = mod1.selection.create('sel_pml',     'Explicit'); sel_pml.set([1 2 3 4 5 6 7 8 12 14 15 16 17 18 19 20 21]);

    sel_au_phys  = mod1.selection.create('sel_au_phys',  'Difference'); sel_au_phys.set('add', {'sel_au_all'});  sel_au_phys.set('subtract', {'sel_pml'});
    sel_au_pml   = mod1.selection.create('sel_au_pml',   'Intersection'); sel_au_pml.set('input', {'sel_au_all', 'sel_pml'});
    sel_gap_phys = mod1.selection.create('sel_gap_phys', 'Difference'); sel_gap_phys.set('add', {'sel_gap_all'}); sel_gap_phys.set('subtract', {'sel_pml'});
    sel_gap_pml  = mod1.selection.create('sel_gap_pml',  'Intersection'); sel_gap_pml.set('input', {'sel_gap_all', 'sel_pml'});
    sel_air_phys = mod1.selection.create('sel_air_phys', 'Difference'); sel_air_phys.set('add', {'sel_air_all'}); sel_air_phys.set('subtract', {'sel_pml'});
    sel_air_pml  = mod1.selection.create('sel_air_pml',  'Intersection'); sel_air_pml.set('input', {'sel_air_all', 'sel_pml'});

    % --- Global Cylindrical + Vertical Dual-LD Stretch Tensor Lambda_cyl (equals I_3 inside physical region!) ---
    vc = mod1.variable.create('var_cyl_pml');
    vc.selection.named('sel_pml');
    vc.set('rho_c',    'sqrt(x^2 + y^2 + 1e-36 [m^2])');
    vc.set('ur_x',     'x/rho_c');
    vc.set('ur_y',     'y/rho_c');
    vc.set('xi_r',     'max(0, (rho_c - rb)/tpml)');
    vc.set('xi_z',     'max(0, (z - z_air_top)/tpml)');
    vc.set('w_hat',    'QNM_omega/w_norm_pml');
    vc.set('gam_hat',  'gamma_pml/w_norm_pml');
    vc.set('Om02_hat', '(omega_0_pml/w_norm_pml)^2');
    vc.set('den_hat',  '(w_hat^2 - Om02_hat - j*w_hat*gam_hat)');

    % Radial stretch s_rho, azimuthal stretch s_phi = tilde_rho / rho, vertical stretch s_z
    vc.set('kap_r',    '1 + (kappa_max - 1 + sigma_max/gamma_pml)*xi_r^2');
    vc.set('wpr2_h',   '(sigma_max*xi_r^2/w_norm_pml)*gam_hat');
    vc.set('sr_w',     'kap_r - wpr2_h/den_hat');
    vc.set('w_dsr',    'w_hat*wpr2_h*(2*w_hat - j*gam_hat)/(den_hat^2)');

    vc.set('fac_p',    'max(0, rho_c - rb)/(3*rho_c)');
    vc.set('kap_p',    '1 + fac_p*(kappa_max - 1 + sigma_max/gamma_pml)*xi_r^2');
    vc.set('wpp2_h',   'fac_p*(sigma_max*xi_r^2/w_norm_pml)*gam_hat');
    vc.set('sp_w',     'kap_p - wpp2_h/den_hat');
    vc.set('w_dsp',    'w_hat*wpp2_h*(2*w_hat - j*gam_hat)/(den_hat^2)');

    vc.set('kap_z',    '1 + (kappa_max - 1 + sigma_max/gamma_pml)*xi_z^2');
    vc.set('wpz2_h',   '(sigma_max*xi_z^2/w_norm_pml)*gam_hat');
    vc.set('sz_w',     'kap_z - wpz2_h/den_hat');
    vc.set('w_dsz',    'w_hat*wpz2_h*(2*w_hat - j*gam_hat)/(den_hat^2)');

    % Cylindrical PML tensor components: L_rr = sp*sz/sr, L_pp = sr*sz/sp, L_zz = sr*sp/sz
    vc.set('L_rr',     'sp_w*sz_w/sr_w');
    vc.set('L_pp',     'sr_w*sz_w/sp_w');
    vc.set('L_zz',     'sr_w*sp_w/sz_w');
    vc.set('w_dLrr',   'L_rr*(w_dsp/sp_w + w_dsz/sz_w - w_dsr/sr_w)');
    vc.set('w_dLpp',   'L_pp*(w_dsr/sr_w + w_dsz/sz_w - w_dsp/sp_w)');
    vc.set('w_dLzz',   'L_zz*(w_dsr/sr_w + w_dsp/sp_w - w_dsz/sz_w)');

    % Cartesian 3x3 symmetric Lambda_cyl and w * d(Lambda_cyl)/dw
    vc.set('Lam_xx',   'L_pp + (L_rr - L_pp)*ur_x*ur_x');
    vc.set('Lam_yy',   'L_pp + (L_rr - L_pp)*ur_y*ur_y');
    vc.set('Lam_xy',   '(L_rr - L_pp)*ur_x*ur_y');
    vc.set('Lam_zz',   'L_zz');
    vc.set('w_dLxx',   'w_dLpp + (w_dLrr - w_dLpp)*ur_x*ur_x');
    vc.set('w_dLyy',   'w_dLpp + (w_dLrr - w_dLpp)*ur_y*ur_y');
    vc.set('w_dLxy',   '(w_dLrr - w_dLpp)*ur_x*ur_y');

    % Magnetic Sauvan derivative inside all PML domains (mu_r = Lambda_cyl)
    vc.set('d_wmu_xx', 'mu0_const*(Lam_xx + w_dLxx)');
    vc.set('d_wmu_yy', 'mu0_const*(Lam_yy + w_dLyy)');
    vc.set('d_wmu_zz', 'mu0_const*(Lam_zz + w_dLzz)');
    vc.set('d_wmu_xy', 'mu0_const*(Lam_xy + w_dLxy)');
    vc.set('d_wmu_xz', '0'); vc.set('d_wmu_yz', '0');

    % --- 1) Silver Nanocube (1-pole Drude Ag) ---
    dual_pml_add_drude_material(mod1, 'cube', 'sel_cube', 'epsiloninf_Ag', 'omegap_Ag', 'omega0_Ag', 'gamma_Ag', true);

    % --- 2) Physical Air & Physical Spacer ---
    va = mod1.variable.create('var_air_phys'); va.selection.named('sel_air_phys');
    va.set('d_weps_xx', 'epsilon0_const*epsilonb'); va.set('d_weps_yy', 'epsilon0_const*epsilonb'); va.set('d_weps_zz', 'epsilon0_const*epsilonb');
    va.set('d_weps_xy', '0'); va.set('d_weps_xz', '0'); va.set('d_weps_yz', '0');
    va.set('d_wmu_xx', 'mu0_const'); va.set('d_wmu_yy', 'mu0_const'); va.set('d_wmu_zz', 'mu0_const');
    va.set('d_wmu_xy', '0'); va.set('d_wmu_xz', '0'); va.set('d_wmu_yz', '0');
    m_ap = mod1.material.create('mat_air_phys', 'Common'); m_ap.selection.named('sel_air_phys');
    m_ap.propertyGroup('def').set('relpermittivity', {'epsilonb' '0' '0' '0' 'epsilonb' '0' '0' '0' 'epsilonb'});
    m_ap.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    m_ap.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    vg = mod1.variable.create('var_gap_phys'); vg.selection.named('sel_gap_phys');
    vg.set('d_weps_xx', 'epsilon0_const*epsilongap'); vg.set('d_weps_yy', 'epsilon0_const*epsilongap'); vg.set('d_weps_zz', 'epsilon0_const*epsilongap');
    vg.set('d_weps_xy', '0'); vg.set('d_weps_xz', '0'); vg.set('d_weps_yz', '0');
    vg.set('d_wmu_xx', 'mu0_const'); vg.set('d_wmu_yy', 'mu0_const'); vg.set('d_wmu_zz', 'mu0_const');
    vg.set('d_wmu_xy', '0'); vg.set('d_wmu_xz', '0'); vg.set('d_wmu_yz', '0');
    m_gp = mod1.material.create('mat_gap_phys', 'Common'); m_gp.selection.named('sel_gap_phys');
    m_gp.propertyGroup('def').set('relpermittivity', {'epsilongap' '0' '0' '0' 'epsilongap' '0' '0' '0' 'epsilongap'});
    m_gp.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    m_gp.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % --- 3) Two-Pole Lorentz-Drude Gold Mirror (Physical + Gold-PML) ---
    % Dimensionless O(1) scaling by w_norm_pml prevents 4th-order AD overflow in COMSOL's arpacknonlinear!
    % Pole 1 (w0 = 0) uses conductivity sigma_Au1; Pole 2 (w0 = 4.57e15) uses scaled dimensionless den_hAu2!
    vau = mod1.variable.create('var_au_disp'); vau.selection.named('sel_au_all');
    vau.set('w_hAu',     'QNM_omega/w_norm_pml');
    vau.set('wp1_hAu',   'omegap_Au_1/w_norm_pml');
    vau.set('gam1_hAu',  'gamma_Au_1/w_norm_pml');
    vau.set('w02_hAu',   'omega0_Au_2/w_norm_pml');
    vau.set('wp2_hAu',   'omegap_Au_2/w_norm_pml');
    vau.set('gam2_hAu',  'gamma_Au_2/w_norm_pml');
    vau.set('den_hAu1',  '(w_hAu^2 - j*w_hAu*gam1_hAu)');
    vau.set('den_hAu2',  '(w_hAu^2 - w02_hAu^2 - j*w_hAu*gam2_hAu)');
    vau.set('epsr_Au2',  'epsiloninf_Au*(1 - (wp2_hAu^2)/den_hAu2)');
    vau.set('sig_Au1',   'epsilon0_const*epsiloninf_Au*omegap_Au_1*(wp1_hAu/(j*w_hAu + gam1_hAu))');
    vau.set('epsr_Au',   'epsiloninf_Au*(1 - (wp1_hAu^2)/den_hAu1 - (wp2_hAu^2)/den_hAu2)');
    vau.set('w_deps_Au', 'epsiloninf_Au*(w_hAu*(wp1_hAu^2)*(2*w_hAu - j*gam1_hAu)/(den_hAu1^2) + w_hAu*(wp2_hAu^2)*(2*w_hAu - j*gam2_hAu)/(den_hAu2^2))');

    vaup = mod1.variable.create('var_au_phys'); vaup.selection.named('sel_au_phys');
    vaup.set('d_weps_xx', 'epsilon0_const*(epsr_Au + w_deps_Au)');
    vaup.set('d_weps_yy', 'd_weps_xx'); vaup.set('d_weps_zz', 'd_weps_xx');
    vaup.set('d_weps_xy', '0'); vaup.set('d_weps_xz', '0'); vaup.set('d_weps_yz', '0');
    vaup.set('d_wmu_xx', 'mu0_const'); vaup.set('d_wmu_yy', 'mu0_const'); vaup.set('d_wmu_zz', 'mu0_const');
    vaup.set('d_wmu_xy', '0'); vaup.set('d_wmu_xz', '0'); vaup.set('d_wmu_yz', '0');
    m_aup = mod1.material.create('mat_au_phys', 'Common'); m_aup.selection.named('sel_au_phys');
    m_aup.propertyGroup('def').set('relpermittivity', {'epsr_Au2' '0' '0' '0' 'epsr_Au2' '0' '0' '0' 'epsr_Au2'});
    m_aup.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    m_aup.propertyGroup('def').set('electricconductivity', {'sig_Au1' '0' '0' '0' 'sig_Au1' '0' '0' '0' 'sig_Au1'});

    % --- 4) Dual-LD PML Strata: Air-PML, Gap-PML, and 2-Pole Gold-PML ---
    % Air-PML
    vap = mod1.variable.create('var_air_pml'); vap.selection.named('sel_air_pml');
    vap.set('d_weps_xx', 'epsilon0_const*epsilonb*(Lam_xx + w_dLxx)');
    vap.set('d_weps_yy', 'epsilon0_const*epsilonb*(Lam_yy + w_dLyy)');
    vap.set('d_weps_zz', 'epsilon0_const*epsilonb*(Lam_zz + w_dLzz)');
    vap.set('d_weps_xy', 'epsilon0_const*epsilonb*(Lam_xy + w_dLxy)');
    vap.set('d_weps_xz', '0'); vap.set('d_weps_yz', '0');
    m_airp = mod1.material.create('mat_air_pml', 'Common'); m_airp.selection.named('sel_air_pml');
    m_airp.propertyGroup('def').set('relpermittivity', {'epsilonb*Lam_xx' 'epsilonb*Lam_xy' '0' 'epsilonb*Lam_xy' 'epsilonb*Lam_yy' '0' '0' '0' 'epsilonb*Lam_zz'});
    m_airp.propertyGroup('def').set('relpermeability', {'Lam_xx' 'Lam_xy' '0' 'Lam_xy' 'Lam_yy' '0' '0' '0' 'Lam_zz'});
    m_airp.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % Gap-PML
    vgp = mod1.variable.create('var_gap_pml'); vgp.selection.named('sel_gap_pml');
    vgp.set('d_weps_xx', 'epsilon0_const*epsilongap*(Lam_xx + w_dLxx)');
    vgp.set('d_weps_yy', 'epsilon0_const*epsilongap*(Lam_yy + w_dLyy)');
    vgp.set('d_weps_zz', 'epsilon0_const*epsilongap*(Lam_zz + w_dLzz)');
    vgp.set('d_weps_xy', 'epsilon0_const*epsilongap*(Lam_xy + w_dLxy)');
    vgp.set('d_weps_xz', '0'); vgp.set('d_weps_yz', '0');
    m_gapp = mod1.material.create('mat_gap_pml', 'Common'); m_gapp.selection.named('sel_gap_pml');
    m_gapp.propertyGroup('def').set('relpermittivity', {'epsilongap*Lam_xx' 'epsilongap*Lam_xy' '0' 'epsilongap*Lam_xy' 'epsilongap*Lam_yy' '0' '0' '0' 'epsilongap*Lam_zz'});
    m_gapp.propertyGroup('def').set('relpermeability', {'Lam_xx' 'Lam_xy' '0' 'Lam_xy' 'Lam_yy' '0' '0' '0' 'Lam_zz'});
    m_gapp.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % Gold-PML: Pole 2 in relpermittivity*Lam, Pole 1 in sigma_Au1*Lam (100% regular at w = 0!)
    vaum = mod1.variable.create('var_au_pml'); vaum.selection.named('sel_au_pml');
    vaum.set('d_weps_xx', 'epsilon0_const*((epsr_Au + w_deps_Au)*Lam_xx + epsr_Au*w_dLxx)');
    vaum.set('d_weps_yy', 'epsilon0_const*((epsr_Au + w_deps_Au)*Lam_yy + epsr_Au*w_dLyy)');
    vaum.set('d_weps_zz', 'epsilon0_const*((epsr_Au + w_deps_Au)*Lam_zz + epsr_Au*w_dLzz)');
    vaum.set('d_weps_xy', 'epsilon0_const*((epsr_Au + w_deps_Au)*Lam_xy + epsr_Au*w_dLxy)');
    vaum.set('d_weps_xz', '0'); vaum.set('d_weps_yz', '0');
    m_aum = mod1.material.create('mat_au_pml', 'Common'); m_aum.selection.named('sel_au_pml');
    m_aum.propertyGroup('def').set('relpermittivity', {'epsr_Au2*Lam_xx' 'epsr_Au2*Lam_xy' '0' 'epsr_Au2*Lam_xy' 'epsr_Au2*Lam_yy' '0' '0' '0' 'epsr_Au2*Lam_zz'});
    m_aum.propertyGroup('def').set('relpermeability', {'Lam_xx' 'Lam_xy' '0' 'Lam_xy' 'Lam_yy' '0' '0' '0' 'Lam_zz'});
    m_aum.propertyGroup('def').set('electricconductivity', {'sig_Au1*Lam_xx' 'sig_Au1*Lam_xy' '0' 'sig_Au1*Lam_xy' 'sig_Au1*Lam_yy' '0' '0' '0' 'sig_Au1*Lam_zz'});

    % Exact 3D Sauvan Dual-Dispersive Norm
    dual_pml_add_sauvan_norm_3d(mod1, 'sel_pml');

    % Pure-emw 3D Physics (ZERO WeakFormPDE!)
    emw = mod1.physics.create('emw', 'ElectromagneticWaves', 'geom1');
    emw.prop('MeshControl').set('SizeControlParameter', 'UserDefined');
    emw.prop('AnalysisMethodology').set('MethodologyOptions', 'Robust');

    % Structured 3D mesh matching reference corner/gap resolution (r_corner/2 corners + 6-layer swept 8-nm gap + swept PML)
    mesh1 = mod1.mesh.create('mesh1');
    mesh1.label('Mesh 1');
    mesh1.feature('size').label('Size');

    ftri1 = mesh1.create('ftri1', 'FreeTri');
    ftri1.selection.set([41]);
    ftri1_sz = ftri1.create('size1', 'Size');
    ftri1_sz.set('custom', 'on');
    ftri1_sz.set('hmax', 'r_corner/2');
    ftri1_sz.set('hmaxactive', true);

    cpf1 = mesh1.create('cpf1', 'CopyFace');
    cpf1.selection('source').set([41]);
    cpf1.selection('destination').set([39 43 44 88 89 92 93]);

    map1 = mesh1.create('map1', 'Map');
    map1.selection.set([37 38 40 42 46 47 50 51 87 90 91 94]);
    map1_dis = map1.create('dis1', 'Distribution');
    map1_dis.selection.set([34 35 38 41 46 48 50 51 52 53 54 56 58 59 60 61 108 113 115 121 124 125 126 127]);
    map1_dis.set('numelem', 8);

    conv1 = mesh1.create('conv1', 'Convert');
    conv1.selection.geom('geom1', 2);
    conv1.selection.set([37 38 40 42 46 47 50 51 87 90 91 94]);
    conv1.set('splitmethod', 'center');

    ftet1 = mesh1.create('ftet1', 'FreeTet');
    ftet1.selection.geom('geom1', 3);
    ftet1.selection.set([11 13]);
    sz_cube = ftet1.create('size1', 'Size');
    sz_cube.selection.set([13]);
    sz_cube.set('custom', 'on');
    sz_cube.set('hmax', 'Lcube/6'); sz_cube.set('hmaxactive', true);
    sz_cube.set('hmin', 'Lcube/10'); sz_cube.set('hminactive', true);
    sz_air = ftet1.create('size2', 'Size');
    sz_air.selection.set([11]);
    sz_air.set('custom', 'on');
    sz_air.set('hmax', '30 [nm]'); sz_air.set('hmaxactive', true);
    sz_air.set('hmin', 'r_corner'); sz_air.set('hminactive', true);

    swe1 = mesh1.create('swe1', 'Sweep');
    swe1.set('facemethod', 'quadlegacy52a');
    dis_gap = swe1.create('dis1', 'Distribution');
    dis_gap.selection.set([10]);
    dis_gap.set('numelem', 6);
    dis_pml = swe1.create('dis2', 'Distribution');
    dis_pml.selection.set([1 2 3 4 5 6 7 8 9 12 14 15 16 17 18 19 20 21]);
    dis_pml.set('numelem', 6);
    mesh1.run;

    % Native arpacknonlinear eigenfrequency study (targeted on gap-plasmon triplet ~0.212+0.012i*wp)
    shift_THz = get_opt(opts, 'shift_THz', (0.212 + 0.012i) * nfactor / (2*pi*1e12));
    neigs     = get_opt(opts, 'neigs', 6);
    dual_pml_setup_study(model, struct('neigs', neigs, 'shift_THz', shift_THz, 'scaling_THz', 120.0, 'expdegnep', 4));

    cfg = struct();
    cfg.sel_scat   = 'sel_cube';
    cfg.sym_factor = 1;
    cfg.Phy = struct('epsilon0', eps0, 'mu0', mu0, 'c', c0);
    cfg.Mat = struct('eps_inf', eps_inf_Ag, 'omegap_Ag', omegap_Ag, 'omega0_Ag', omega0_Ag, ...
                     'gamma', gamma_Ag, 'eps_b', 1.0, 'nfactor', nfactor, 'lambdap_Ag', 2*pi*c0/omegap_Ag);
    cfg.Au_params = struct('eps_inf', 6.0, 'wp1', 5.37e15, 'gam1', 6.22e13, 'w01', 0.0, ...
                           'wp2', 2.26e15, 'gam2', 1.33e15, 'w02', 4.57e15);
    cfg.w_min = 0.14 * nfactor; cfg.w_max = 0.30 * nfactor;
    cfg.map_plane = 'XZ'; cfg.map_range = 90e-9; cfg.map_npts = 200; cfg.map_abs_coords = false;
    cfg.mph_path = save_comsol_model(model, model_tag, opts);
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
