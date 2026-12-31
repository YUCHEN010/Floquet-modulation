% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   build_SphereF_DualPML.m   [Figs. 2, 3, 8]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained 2D Axisymmetric (m = 1) PURE-emw COMSOL 6.4 QNM
%   model builder for the silver nanosphere (r0 = 30 nm, Drude eps_inf = 3,
%   wp*sqrt(eps_inf) = 1.3659e16 rad/s, gamma = 0.0023*wp*sqrt(eps_inf))
%   truncated by a Causal Second-Order Spherical Dual Lorentz-Drude PML.
%
%   ZERO WeakFormPDE, ZERO WeakContribution, ZERO built-in pml1, ZERO MAN 8.3!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [model, cfg] = build_SphereF_DualPML(model_tag, opts)
    if nargin < 1 || isempty(model_tag), model_tag = 'FUSION_SphereF_DualPML'; end
    if nargin < 2, opts = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 299792458.0;

    nfactor       = 1.3659e16;
    eps_inf       = 3.0;
    omegap_Ag     = nfactor / sqrt(eps_inf);
    gamma_Ag      = 0.0023 * nfactor;
    omega0_Ag     = 0.0;
    r0            = 30e-9;
    rb            = get_opt(opts, 'rb',   240e-9);
    tpml          = get_opt(opts, 'tpml', 220e-9);

    try ModelUtil.remove(model_tag); catch, end
    model = ModelUtil.create(model_tag);
    model.label([model_tag '.mph']);

    % Global physical & geometric parameters
    model.param.set('omegap_Ag',     sprintf('%.15e [rad/s]', omegap_Ag));
    model.param.set('gamma_Ag',      sprintf('%.15e [rad/s]', gamma_Ag));
    model.param.set('omega0_Ag',     '0 [rad/s]');
    model.param.set('epsiloninf_Ag', sprintf('%.15g', eps_inf));
    model.param.set('epsilonb',      '1');
    model.param.set('r0',            sprintf('%.15e [m]', r0));
    model.param.set('rb',            sprintf('%.15e [m]', rb));
    model.param.set('tpml',          sprintf('%.15e [m]', tpml));

    % Causal dual-LD absorber global parameters
    pml_opts = struct('kappa_max', 3.5, 'sigma_factor', 20.0, ...
                      'f_gam_pml_THz', 25000.0, 'f_0_pml_THz', 0.2, 'f_norm_THz', 1000.0);
    if isfield(opts, 'kappa_max'),    pml_opts.kappa_max    = opts.kappa_max; end
    if isfield(opts, 'sigma_factor'), pml_opts.sigma_factor = opts.sigma_factor; end
    dual_pml_add_params(model, pml_opts);

    % 2D Axisymmetric half-disk geometry
    mod1 = model.component.create('mod1', false);
    g = mod1.geom.create('geom1', 2);
    g.axisymmetric(true);
    g.lengthUnit('m');

    c1 = g.create('c_pml', 'Circle');
    c1.set('r', 'rb+tpml'); c1.set('angle', 180); c1.set('rot', -90);
    c1.set('layername', {'PML'}); c1.set('layer', {'tpml'}); c1.set('selresult', true);

    c2 = g.create('c_air', 'Circle');
    c2.set('r', 'rb'); c2.set('angle', 180); c2.set('rot', -90); c2.set('selresult', true);

    c3 = g.create('c_sph', 'Circle');
    c3.set('r', 'r0'); c3.set('angle', 180); c3.set('rot', -90); c3.set('selresult', true);
    g.run;

    % Domain selections
    s_sph = mod1.selection.create('sel_sph', 'Union');      s_sph.set('input', {'geom1_c_sph_dom'});
    s_air = mod1.selection.create('sel_air', 'Difference'); s_air.set('add', {'geom1_c_air_dom'}); s_air.set('subtract', {'geom1_c_sph_dom'});
    s_pml = mod1.selection.create('sel_pml', 'Difference'); s_pml.set('add', {'geom1_c_pml_dom'}); s_pml.set('subtract', {'geom1_c_air_dom'});
    s_out = mod1.selection.create('sel_out', 'Difference'); s_out.set('add', {'geom1_c_pml_dom'}); s_out.set('subtract', {'geom1_c_sph_dom'});

    % --- Variables & Materials ---
    % 1) Silver sphere (pure Drude via conductivity in emw, exact Sauvan derivative)
    vs = mod1.variable.create('var_sph');
    vs.selection.named('sel_sph');
    vs.set('den_Ag',    '(QNM_omega^2 - omega0_Ag^2 - j*QNM_omega*gamma_Ag)');
    vs.set('d_weps_rr', 'epsilon0_const*epsiloninf_Ag*(1 + omegap_Ag^2*(QNM_omega^2 + omega0_Ag^2)/(den_Ag^2))');
    vs.set('d_weps_pp', 'd_weps_rr');
    vs.set('d_weps_zz', 'd_weps_rr');
    vs.set('d_weps_rz', '0');
    vs.set('d_wmu_rr',  'mu0_const'); vs.set('d_wmu_pp', 'mu0_const'); vs.set('d_wmu_zz', 'mu0_const'); vs.set('d_wmu_rz', '0');

    mat_sph = mod1.material.create('mat_sph', 'Common');
    mat_sph.selection.named('sel_sph');
    mat_sph.propertyGroup('def').set('relpermittivity', {'epsiloninf_Ag' '0' '0' '0' 'epsiloninf_Ag' '0' '0' '0' 'epsiloninf_Ag'});
    mat_sph.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    sig_Ag = 'epsilon0_const*epsiloninf_Ag*omegap_Ag^2/(j*QNM_omega + gamma_Ag)';
    mat_sph.propertyGroup('def').set('electricconductivity', {sig_Ag '0' '0' '0' sig_Ag '0' '0' '0' sig_Ag});

    % 2) Air gap
    va = mod1.variable.create('var_air');
    va.selection.named('sel_air');
    va.set('d_weps_rr', 'epsilon0_const*epsilonb'); va.set('d_weps_pp', 'epsilon0_const*epsilonb'); va.set('d_weps_zz', 'epsilon0_const*epsilonb'); va.set('d_weps_rz', '0');
    va.set('d_wmu_rr',  'mu0_const'); va.set('d_wmu_pp', 'mu0_const'); va.set('d_wmu_zz', 'mu0_const'); va.set('d_wmu_rz', '0');

    mat_air = mod1.material.create('mat_air', 'Common');
    mat_air.selection.named('sel_air');
    mat_air.propertyGroup('def').set('relpermittivity', {'epsilonb' '0' '0' '0' 'epsilonb' '0' '0' '0' 'epsilonb'});
    mat_air.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    mat_air.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % 3) Causal 2nd-order Spherical Dual-LD PML in 2D axisymmetric (r, phi, z)
    vp = mod1.variable.create('var_dual_pml');
    vp.selection.named('sel_pml');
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
    % Cylindrical (r, phi, z) tensor entries: [rr, 0, rz; 0, pp, 0; rz, 0, zz]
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

    mat_pml = mod1.material.create('mat_pml', 'Common');
    mat_pml.selection.named('sel_pml');
    mat_pml.propertyGroup('def').set('relpermittivity', {'epsilonb*L_rr' '0' 'epsilonb*L_rz' '0' 'epsilonb*L_pp' '0' 'epsilonb*L_rz' '0' 'epsilonb*L_zz'});
    mat_pml.propertyGroup('def').set('relpermeability', {'L_rr' '0' 'L_rz' '0' 'L_pp' '0' 'L_rz' '0' 'L_zz'});
    mat_pml.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});

    % --- Exact m = 1 Axisymmetric Sauvan Dual-Dispersive Derivative Norm ---
    intAll = mod1.cpl.create('intop_all', 'Integration'); intAll.selection.all;            intAll.set('opname', 'intAll'); intAll.set('intorder', 4);
    intPML = mod1.cpl.create('intop_pml', 'Integration'); intPML.selection.named('sel_pml'); intPML.set('opname', 'intPML'); intPML.set('intorder', 4);

    vq = mod1.variable.create('var_sauvan_qn');
    % For m=1: E~(cos, j*sin, cos) -> (+Er^2 - Ephi^2 + Ez^2); H~(j*sin, cos, j*sin) -> (-Hr^2 + Hphi^2 - Hz^2)
    vq.set('Ed_weps_E', 'd_weps_rr*emw.Er^2 + d_weps_zz*emw.Ez^2 + 2*d_weps_rz*emw.Er*emw.Ez - d_weps_pp*emw.Ephi^2');
    vq.set('Hd_wmu_H',  '-d_wmu_rr*emw.Hr^2 - d_wmu_zz*emw.Hz^2 - 2*d_wmu_rz*emw.Hr*emw.Hz + d_wmu_pp*emw.Hphi^2');
    vq.set('QN',        'intAll(2*pi*r*(Ed_weps_E - Hd_wmu_H))');
    vq.set('E_dot_D',   'emw.Er*emw.Dr - emw.Ephi*emw.Dphi + emw.Ez*emw.Dz');
    vq.set('H_dot_B',   '-emw.Hr*emw.Br + emw.Hphi*emw.Bphi - emw.Hz*emw.Bz');
    vq.set('QN_bal',    'intAll(2*pi*r*(E_dot_D + H_dot_B))');
    vq.set('eta_PML',   'real(intPML(2*pi*r*(abs(emw.Er)^2+abs(emw.Ephi)^2+abs(emw.Ez)^2)))/(real(intAll(2*pi*r*(abs(emw.Er)^2+abs(emw.Ephi)^2+abs(emw.Ez)^2)))+1e-30)');

    % Pure-emw 2D Axisymmetric Physics (m = 1, ZERO WeakFormPDE!)
    emw = mod1.physics.create('emw', 'ElectromagneticWaves', 'geom1');
    emw.prop('outofplanewavenumber').set('mFloquet', '1');
    emw.prop('MeshControl').set('SizeControlParameter', 'UserDefined');
    emw.prop('AnalysisMethodology').set('MethodologyOptions', 'Robust');

    % Fine triangular mesh
    mesh1 = mod1.mesh.create('mesh1');
    ftri = mesh1.create('ftri', 'FreeTri');
    sz1 = ftri.create('sz1', 'Size'); sz1.selection.geom('geom1', 2); sz1.selection.named('sel_sph');
    sz1.set('custom', 'on'); sz1.set('hmaxactive', true); sz1.set('hmax', sprintf('%.15e', r0 / 14));
    sz2 = ftri.create('sz2', 'Size'); sz2.selection.geom('geom1', 2); sz2.selection.named('sel_out');
    sz2.set('custom', 'on'); sz2.set('hmaxactive', true); sz2.set('hmax', sprintf('%.15e', 24e-9));
    mesh1.run;

    % Native arpacknonlinear eigenfrequency study
    fn_THz = nfactor / (2 * pi * 1e12);
    st_opts = struct('neigs', 12, 'shift_THz', 0.43 * fn_THz, 'scaling_THz', 150.0, 'expdegnep', 4);
    dual_pml_setup_study(model, st_opts);

    cfg = struct();
    cfg.Phy = struct('epsilon0', eps0, 'mu0', mu0, 'c', c0);
    cfg.Mat = struct('eps_inf', eps_inf, 'omegap_Ag', omegap_Ag, 'omega0_Ag', omega0_Ag, ...
                     'gamma', gamma_Ag, 'eps_b', 1.0, 'nfactor', nfactor);
    cfg.r0 = r0; cfg.rb = rb; cfg.tpml = tpml; cfg.fn_THz = fn_THz;
    cfg.mph_path = save_comsol_model(model, model_tag, opts);
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
