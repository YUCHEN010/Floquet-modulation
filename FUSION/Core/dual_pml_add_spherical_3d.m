% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   dual_pml_add_spherical_3d.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Defines the exact 3D Spherical Causal Second-Order Dual Lorentz-Drude
%   Absorber tensors (eps_abs = eps_b * Lambda_sph, mu_abs = mu_b * Lambda_sph)
%   and their exact frequency derivatives d(omega*Lambda_sph)/d(omega) for
%   the Sauvan dual-dispersive derivative norm on selection sel_pml.
%
%   Spherical stretch (r in [rb, rb + tpml], xi = (r - rb)/tpml):
%     s_r(r, w)     = kappa_r(xi)     - wp_r^2(xi)     / D(w)
%     s_theta(r, w) = kappa_theta(xi) - wp_theta^2(xi) / D(w)
%     D(w) = w^2 - omega_0_pml^2 - j*w*gamma_pml   (COMSOL e^{+j*w*t})
%     Lambda_rr = s_theta^2 / s_r,   Lambda_tt = s_r
%     Lambda_sph = Lambda_tt * I_3 + (Lambda_rr - Lambda_tt) * r_hat * r_hat^T
%
%   Zero WeakFormPDE, zero built-in pml1, exact crossing symmetry
%   Lambda(-w*) = Lambda*(w), regular at w = 0, impedance-matched at r = rb!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function dual_pml_add_spherical_3d(comp, sel_pml, eps_b_expr, mu_b_expr)
    if nargin < 3 || isempty(eps_b_expr), eps_b_expr = 'epsilonb'; end
    if nargin < 4 || isempty(mu_b_expr),  mu_b_expr  = '1'; end

    v = comp.variable.create('var_dual_pml');
    v.selection.named(sel_pml);
    v.label('Causal 2nd-Order Spherical Dual-LD PML Variables');

    % Spherical radius and dimensionless depth xi in [0, 1]
    v.set('r_sph',    'sqrt(x^2 + y^2 + z^2 + 1e-36 [m^2])');
    v.set('xi_pml',   'max(0, (r_sph - rb)/tpml)');
    v.set('ur_x',     'x/r_sph');
    v.set('ur_y',     'y/r_sph');
    v.set('ur_z',     'z/r_sph');

    % Radial & tangential (exact radial integral of xi^2) dual-LD profiles
    v.set('kappa_r0', '1 + (kappa_max - 1)*xi_pml^2');
    v.set('sigma_r',  'sigma_max*xi_pml^2');
    v.set('kappa_r',  'kappa_r0 + sigma_r/gamma_pml');

    v.set('fac_th',   'max(0, r_sph - rb)/(3*r_sph)');
    v.set('kappa_t',  '1 + fac_th*(kappa_max - 1 + sigma_max/gamma_pml)*xi_pml^2');

    % Dimensionless scaled rational factors for COMSOL 4th-order AD stability
    v.set('w_hat',     'QNM_omega/w_norm_pml');
    v.set('gam_hat',   'gamma_pml/w_norm_pml');
    v.set('Om02_hat',  '(omega_0_pml/w_norm_pml)^2');
    v.set('wpr2_hat',  '(sigma_r/w_norm_pml)*gam_hat');
    v.set('wpt2_hat',  'fac_th*(sigma_max*xi_pml^2/w_norm_pml)*gam_hat');
    v.set('den_hat',   '(w_hat^2 - Om02_hat - j*w_hat*gam_hat)');

    % Causal stretch functions s_r(w) and s_theta(w) satisfying s(-w*) = s*(w)
    v.set('sr_w',      'kappa_r - wpr2_hat/den_hat');
    v.set('st_w',      'kappa_t - wpt2_hat/den_hat');

    % Exact frequency derivatives w * ds/dw = w_hat * ds/d(w_hat)
    v.set('w_dsr',     'w_hat*wpr2_hat*(2*w_hat - j*gam_hat)/(den_hat^2)');
    v.set('w_dst',     'w_hat*wpt2_hat*(2*w_hat - j*gam_hat)/(den_hat^2)');

    % Spherical PML tensor components & exact Sauvan derivatives d(w*Lam)/dw
    v.set('Lam_tt',    'sr_w');
    v.set('Lam_rr',    '(st_w^2)/sr_w');
    v.set('d_wLam_tt', 'sr_w + w_dsr');
    v.set('d_wLam_rr', 'Lam_rr + (2*st_w*w_dst*sr_w - (st_w^2)*w_dsr)/(sr_w^2)');
    v.set('Lam_diff',  'Lam_rr - Lam_tt');
    v.set('dLam_diff', 'd_wLam_rr - d_wLam_tt');

    % Full symmetric 3x3 Cartesian tensor Lambda_sph
    v.set('Lam_xx', 'Lam_tt + Lam_diff*ur_x*ur_x');
    v.set('Lam_yy', 'Lam_tt + Lam_diff*ur_y*ur_y');
    v.set('Lam_zz', 'Lam_tt + Lam_diff*ur_z*ur_z');
    v.set('Lam_xy', 'Lam_diff*ur_x*ur_y');
    v.set('Lam_xz', 'Lam_diff*ur_x*ur_z');
    v.set('Lam_yz', 'Lam_diff*ur_y*ur_z');

    % Exact Sauvan dual-dispersive derivative tensors d(w*eps)/dw and d(w*mu)/dw
    v.set('d_weps_xx', ['epsilon0_const*' eps_b_expr '*(d_wLam_tt + dLam_diff*ur_x*ur_x)']);
    v.set('d_weps_yy', ['epsilon0_const*' eps_b_expr '*(d_wLam_tt + dLam_diff*ur_y*ur_y)']);
    v.set('d_weps_zz', ['epsilon0_const*' eps_b_expr '*(d_wLam_tt + dLam_diff*ur_z*ur_z)']);
    v.set('d_weps_xy', ['epsilon0_const*' eps_b_expr '*(dLam_diff*ur_x*ur_y)']);
    v.set('d_weps_xz', ['epsilon0_const*' eps_b_expr '*(dLam_diff*ur_x*ur_z)']);
    v.set('d_weps_yz', ['epsilon0_const*' eps_b_expr '*(dLam_diff*ur_y*ur_z)']);

    v.set('d_wmu_xx',  ['mu0_const*' mu_b_expr '*(d_wLam_tt + dLam_diff*ur_x*ur_x)']);
    v.set('d_wmu_yy',  ['mu0_const*' mu_b_expr '*(d_wLam_tt + dLam_diff*ur_y*ur_y)']);
    v.set('d_wmu_zz',  ['mu0_const*' mu_b_expr '*(d_wLam_tt + dLam_diff*ur_z*ur_z)']);
    v.set('d_wmu_xy',  ['mu0_const*' mu_b_expr '*(dLam_diff*ur_x*ur_y)']);
    v.set('d_wmu_xz',  ['mu0_const*' mu_b_expr '*(dLam_diff*ur_x*ur_z)']);
    v.set('d_wmu_yz',  ['mu0_const*' mu_b_expr '*(dLam_diff*ur_y*ur_z)']);

    % Impedance-matched dispersive material directly in COMSOL emw
    mat_pml = comp.material.create('mat_pml', 'Common');
    mat_pml.selection.named(sel_pml);
    mat_pml.label('Causal Dual-LD Spherical PML');
    mat_pml.propertyGroup('def').set('relpermittivity', { ...
        [eps_b_expr '*Lam_xx'], [eps_b_expr '*Lam_xy'], [eps_b_expr '*Lam_xz'], ...
        [eps_b_expr '*Lam_xy'], [eps_b_expr '*Lam_yy'], [eps_b_expr '*Lam_yz'], ...
        [eps_b_expr '*Lam_xz'], [eps_b_expr '*Lam_yz'], [eps_b_expr '*Lam_zz']});
    mat_pml.propertyGroup('def').set('relpermeability', { ...
        [mu_b_expr '*Lam_xx'],  [mu_b_expr '*Lam_xy'],  [mu_b_expr '*Lam_xz'], ...
        [mu_b_expr '*Lam_xy'],  [mu_b_expr '*Lam_yy'],  [mu_b_expr '*Lam_yz'], ...
        [mu_b_expr '*Lam_xz'],  [mu_b_expr '*Lam_yz'],  [mu_b_expr '*Lam_zz']});
    mat_pml.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});
end
