% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   build_LorentzSphere_3D_DualPML.m   [Fig. 7]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained 2D Axisymmetric (m = 1) PURE-emw COMSOL 6.4 QNM
%   model builder for the 3D strongly dispersive time-varying Lorentz
%   sphere (Ptitcyn et al., LPR 17, 2100683, 2023, Fig. 5(e): omega0 = wn,
%   gamma = wn/120, omegap = sqrt(1.12)*wn, R = 1.824*c0/wn) truncated by
%   a Causal Second-Order Spherical Dual Lorentz-Drude PML.
%
%   ZERO WeakFormPDE, ZERO WeakContribution, ZERO built-in pml1, ZERO MAN 8.3!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [model, cfg] = build_LorentzSphere_3D_DualPML(caseName, model_tag, opts)
    if nargin < 1 || isempty(caseName),  caseName  = 'Fig5e'; end
    if nargin < 2 || isempty(model_tag), model_tag = ['FUSION_LorentzSphere_DualPML_' caseName]; end
    if nargin < 3, opts = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12; mu0 = 4*pi*1e-7; c0 = 299792458.0;

    omega_n  = 2 * pi * 100e12;
    lambda_n = 2 * pi * c0 / omega_n;

    cfg = struct();
    cfg.caseName   = caseName;
    cfg.omega_n    = omega_n;
    cfg.lambda_n   = lambda_n;
    cfg.eps_inf    = 1.0;
    cfg.eps_b      = 1.0;
    cfg.Ms         = 0.9;
    cfg.E0         = 1.0;
    cfg.omega0_L   = omega_n;
    cfg.gamma_L    = omega_n / 120;
    cfg.omegap_L   = sqrt(1.12) * omega_n;
    cfg.R          = 1.824 * c0 / omega_n;
    cfg.omega_inc  = 1.0 * omega_n;
    cfg.T0         = 1.934 * (2*pi / omega_n);
    cfg.t0         = 8 * cfg.T0;
    cfg.omega_m    = omega_n / 2;
    cfg.r_A        = [0; 0; 2.432 * c0 / omega_n];
    cfg.r_B        = [2.432 * c0 / omega_n; 0; 0];
    cfg.rb         = 1.45 * cfg.R;
    cfg.tpml       = 0.85 * cfg.R;
    cfg.hmax_sph   = cfg.R / 10;
    cfg.hmax_air   = cfg.R / 6;

    try ModelUtil.remove(model_tag); catch, end
    model = ModelUtil.create(model_tag);
    model.label([model_tag '.mph']);

    model.param.set('omegap_L',      sprintf('%.15e [rad/s]', cfg.omegap_L));
    model.param.set('gamma_L',       sprintf('%.15e [rad/s]', cfg.gamma_L));
    model.param.set('omega0_L',      sprintf('%.15e [rad/s]', cfg.omega0_L));
    model.param.set('epsiloninf_L',  '1');
    model.param.set('epsilonb',      '1');
    model.param.set('r0',            sprintf('%.15e [m]', cfg.R));
    model.param.set('rb',            sprintf('%.15e [m]', cfg.rb));
    model.param.set('tpml',          sprintf('%.15e [m]', cfg.tpml));

    % Causal dual-LD absorber parameters (scaled to omega_n = 100 THz)
    pml_opts = struct('kappa_max', 3.5, 'sigma_factor', 15.0, ...
                      'f_gam_pml_THz', 15000.0, 'f_0_pml_THz', 0.1, 'f_norm_THz', 100.0);
    if isfield(opts, 'kappa_max'),    pml_opts.kappa_max    = opts.kappa_max; end
    if isfield(opts, 'sigma_factor'), pml_opts.sigma_factor = opts.sigma_factor; end
    dual_pml_add_params(model, pml_opts);

    % 2D Axisymmetric half-disk geometry
    mod1  = model.component.create('mod1', false);
    geom1 = mod1.geom.create('geom1', 2);
    geom1.axisymmetric(true); geom1.lengthUnit('m');

    c_pml = geom1.create('c_pml', 'Circle');
    c_pml.set('r', 'rb+tpml'); c_pml.set('angle', 180); c_pml.set('rot', -90);
    c_pml.set('layername', {'PML'}); c_pml.set('layer', {'tpml'}); c_pml.set('selresult', true);
    c_air = geom1.create('c_air', 'Circle');
    c_air.set('r', 'rb'); c_air.set('angle', 180); c_air.set('rot', -90); c_air.set('selresult', true);
    c_sph = geom1.create('c_sph', 'Circle');
    c_sph.set('r', 'r0'); c_sph.set('angle', 180); c_sph.set('rot', -90); c_sph.set('selresult', true);
    geom1.run;

    s_sph = mod1.selection.create('sel_sph', 'Union');      s_sph.set('input', {'geom1_c_sph_dom'});
    s_air = mod1.selection.create('sel_air', 'Difference'); s_air.set('add', {'geom1_c_air_dom'}); s_air.set('subtract', {'geom1_c_sph_dom'});
    s_pml = mod1.selection.create('sel_pml', 'Difference'); s_pml.set('add', {'geom1_c_pml_dom'}); s_pml.set('subtract', {'geom1_c_air_dom'});
    s_out = mod1.selection.create('sel_out', 'Difference'); s_out.set('add', {'geom1_c_pml_dom'}); s_out.set('subtract', {'geom1_c_sph_dom'});

    % 1) Lorentz dispersive sphere directly in emw (dimensionless O(1) scaling for COMSOL 4th-order AD!)
    vs = mod1.variable.create('var_sph'); vs.selection.named('sel_sph');
    vs.set('w_hL',      'QNM_omega/w_norm_pml');
    vs.set('w0_hL',     'omega0_L/w_norm_pml');
    vs.set('wp_hL',     'omegap_L/w_norm_pml');
    vs.set('gam_hL',    'gamma_L/w_norm_pml');
    vs.set('den_hL',    '(w_hL^2 - w0_hL^2 - j*w_hL*gam_hL)');
    vs.set('epsr_L',    'epsiloninf_L*(1 - (wp_hL^2)/den_hL)');
    vs.set('d_weps_rr', 'epsilon0_const*epsiloninf_L*(1 + (wp_hL^2)*(w_hL^2 + w0_hL^2)/(den_hL^2))');
    vs.set('d_weps_pp', 'd_weps_rr'); vs.set('d_weps_zz', 'd_weps_rr'); vs.set('d_weps_rz', '0');
    vs.set('d_wmu_rr',  'mu0_const'); vs.set('d_wmu_pp', 'mu0_const'); vs.set('d_wmu_zz', 'mu0_const'); vs.set('d_wmu_rz', '0');

    mat_sph = mod1.material.create('mat_sph', 'Common'); mat_sph.selection.named('sel_sph');
    mat_sph.propertyGroup('def').set('relpermittivity', {'epsr_L' '0' '0' '0' 'epsr_L' '0' '0' '0' 'epsr_L'});
    mat_sph.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    mat_sph.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % 2) Air gap
    va = mod1.variable.create('var_air'); va.selection.named('sel_air');
    va.set('d_weps_rr', 'epsilon0_const*epsilonb'); va.set('d_weps_pp', 'epsilon0_const*epsilonb'); va.set('d_weps_zz', 'epsilon0_const*epsilonb'); va.set('d_weps_rz', '0');
    va.set('d_wmu_rr',  'mu0_const'); va.set('d_wmu_pp', 'mu0_const'); va.set('d_wmu_zz', 'mu0_const'); va.set('d_wmu_rz', '0');

    mat_air = mod1.material.create('mat_air', 'Common'); mat_air.selection.named('sel_air');
    mat_air.propertyGroup('def').set('relpermittivity', {'epsilonb' '0' '0' '0' 'epsilonb' '0' '0' '0' 'epsilonb'});
    mat_air.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    mat_air.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % 3) Causal 2nd-Order Spherical Dual-LD PML (2D axisymmetric)
    vp = mod1.variable.create('var_dual_pml'); vp.selection.named('sel_pml');
    vp.set('R_sph',    'sqrt(r^2 + z^2 + 1e-36 [m^2])');
    vp.set('xi_pml',   'max(0, (R_sph - rb)/tpml)');
    vp.set('u_r',      'r/R_sph');
    vp.set('u_z',      'z/R_sph');
    vp.set('kappa_r0', '1 + (kappa_max - 1)*xi_pml^2');
    vp.set('sigma_r',  'sigma_max*xi_pml^2');
    vp.set('kappa_r',  'kappa_r0 + sigma_r/gamma_pml');
    vp.set('fac_th',   'max(0, R_sph - rb)/(3*R_sph)');
    vp.set('kappa_t',  '1 + fac_th*(kappa_max - 1 + sigma_max/gamma_pml)*xi_pml^2');
    vp.set('w_hat',    'QNM_omega/w_norm_pml');
    vp.set('gam_hat',  'gamma_pml/w_norm_pml');
    vp.set('Om02_hat', '(omega_0_pml/w_norm_pml)^2');
    vp.set('wpr2_hat', '(sigma_r/w_norm_pml)*gam_hat');
    vp.set('wpt2_hat', 'fac_th*(sigma_max*xi_pml^2/w_norm_pml)*gam_hat');
    vp.set('den_hat',  '(w_hat^2 - Om02_hat - j*w_hat*gam_hat)');
    vp.set('sr_w',     'kappa_r - wpr2_hat/den_hat');
    vp.set('st_w',     'kappa_t - wpt2_hat/den_hat');
    vp.set('w_dsr',    'w_hat*wpr2_hat*(2*w_hat - j*gam_hat)/(den_hat^2)');
    vp.set('w_dst',    'w_hat*wpt2_hat*(2*w_hat - j*gam_hat)/(den_hat^2)');
    vp.set('Lam_tt',   'sr_w');
    vp.set('Lam_rr',   '(st_w^2)/sr_w');
    vp.set('d_wLam_tt','sr_w + w_dsr');
    vp.set('d_wLam_rr','Lam_rr + (2*st_w*w_dst*sr_w - (st_w^2)*w_dsr)/(sr_w^2)');
    vp.set('Lam_diff', 'Lam_rr - Lam_tt');
    vp.set('dLam_diff','d_wLam_rr - d_wLam_tt');
    vp.set('L_rr', 'Lam_tt + Lam_diff*u_r*u_r');
    vp.set('L_pp', 'Lam_tt');
    vp.set('L_zz', 'Lam_tt + Lam_diff*u_z*u_z');
    vp.set('L_rz', 'Lam_diff*u_r*u_z');
    vp.set('d_weps_rr', 'epsilon0_const*epsilonb*(d_wLam_tt + dLam_diff*u_r*u_r)');
    vp.set('d_weps_pp', 'epsilon0_const*epsilonb*d_wLam_tt');
    vp.set('d_weps_zz', 'epsilon0_const*epsilonb*(d_wLam_tt + dLam_diff*u_z*u_z)');
    vp.set('d_weps_rz', 'epsilon0_const*epsilonb*dLam_diff*u_r*u_z');
    vp.set('d_wmu_rr',  'mu0_const*(d_wLam_tt + dLam_diff*u_r*u_r)');
    vp.set('d_wmu_pp',  'mu0_const*d_wLam_tt');
    vp.set('d_wmu_zz',  'mu0_const*(d_wLam_tt + dLam_diff*u_z*u_z)');
    vp.set('d_wmu_rz',  'mu0_const*dLam_diff*u_r*u_z');

    mat_pml = mod1.material.create('mat_pml', 'Common'); mat_pml.selection.named('sel_pml');
    mat_pml.propertyGroup('def').set('relpermittivity', {'epsilonb*L_rr' '0' 'epsilonb*L_rz' '0' 'epsilonb*L_pp' '0' 'epsilonb*L_rz' '0' 'epsilonb*L_zz'});
    mat_pml.propertyGroup('def').set('relpermeability', {'L_rr' '0' 'L_rz' '0' 'L_pp' '0' 'L_rz' '0' 'L_zz'});
    mat_pml.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % Exact m = 1 Axisymmetric Sauvan Dual-Dispersive Norm
    intAll = mod1.cpl.create('intop_all', 'Integration'); intAll.selection.all;            intAll.set('opname', 'intAll'); intAll.set('intorder', 4);
    intPML = mod1.cpl.create('intop_pml', 'Integration'); intPML.selection.named('sel_pml'); intPML.set('opname', 'intPML'); intPML.set('intorder', 4);
    vq = mod1.variable.create('var_sauvan_qn');
    vq.set('Ed_weps_E', 'd_weps_rr*emw.Er^2 + d_weps_zz*emw.Ez^2 + 2*d_weps_rz*emw.Er*emw.Ez - d_weps_pp*emw.Ephi^2');
    vq.set('Hd_wmu_H',  '-d_wmu_rr*emw.Hr^2 - d_wmu_zz*emw.Hz^2 - 2*d_wmu_rz*emw.Hr*emw.Hz + d_wmu_pp*emw.Hphi^2');
    vq.set('QN',        'intAll(2*pi*r*(Ed_weps_E - Hd_wmu_H))');
    vq.set('eta_PML',   'real(intPML(2*pi*r*(abs(emw.Er)^2+abs(emw.Ephi)^2+abs(emw.Ez)^2)))/(real(intAll(2*pi*r*(abs(emw.Er)^2+abs(emw.Ephi)^2+abs(emw.Ez)^2)))+1e-30)');

    % Pure-emw 2D Axisymmetric Physics (m = 1, ZERO WeakFormPDE!)
    emw = mod1.physics.create('emw', 'ElectromagneticWaves', 'geom1');
    emw.prop('outofplanewavenumber').set('mFloquet', '1');
    emw.prop('MeshControl').set('SizeControlParameter', 'UserDefined');
    emw.prop('AnalysisMethodology').set('MethodologyOptions', 'Robust');

    % Controlled 2D FreeTri Mesh
    mesh1 = mod1.mesh.create('mesh1');
    ftri = mesh1.create('ftri', 'FreeTri');
    sz1 = ftri.create('sz1', 'Size'); sz1.selection.geom('geom1', 2); sz1.selection.named('sel_sph');
    sz1.set('custom', 'on'); sz1.set('hmaxactive', true); sz1.set('hmax', sprintf('%.15e', cfg.hmax_sph));
    sz2 = ftri.create('sz2', 'Size'); sz2.selection.geom('geom1', 2); sz2.selection.named('sel_out');
    sz2.set('custom', 'on'); sz2.set('hmaxactive', true); sz2.set('hmax', sprintf('%.15e', cfg.hmax_air));
    mesh1.run;

    % Native arpacknonlinear eigenfrequency study
    dual_pml_setup_study(model, struct('neigs', 80, 'shift_THz', 100.0, 'scaling_THz', 60.0, 'expdegnep', 4));
    cfg.mph_path = save_comsol_model(model, model_tag, opts);
end
