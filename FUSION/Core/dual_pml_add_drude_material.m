% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   dual_pml_add_drude_material.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Defines a single-pole Lorentz-Drude metal (or dielectric) directly in
%   native COMSOL emw (ZERO WeakFormPDE, ZERO WeakContribution!) together
%   with its exact Sauvan derivative tensor components (d_weps_xx..yz,
%   d_wmu_xx..yz).
%
%   Under COMSOL e^{+j*omega*t}:
%     eps_r(w) = eps_inf * (1 - wp^2 / (w^2 - w0^2 - j*w*gamma))
%     d(w*eps)/dw = eps0*eps_inf * [1 + wp^2*(w^2 + w0^2)/(w^2 - w0^2 - j*w*gamma)^2]
%
%   When w0 == 0 (pure Drude), expresses the pole via electric conductivity
%     sigma = eps0*eps_inf*wp^2 / (j*w + gamma)
%   which avoids any 1/w singularity at w = 0 inside COMSOL's AD engine!
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function dual_pml_add_drude_material(comp, tagPrefix, selName, eps_inf_expr, wp_expr, w0_expr, gam_expr, is_pure_drude)
    if nargin < 8, is_pure_drude = true; end

    v = comp.variable.create(['var_' tagPrefix]);
    v.selection.named(selName);
    v.label(['Dispersive Sauvan Variables: ' tagPrefix]);

    den_name = ['den_' tagPrefix];
    eps_name = ['epsr_' tagPrefix];
    v.set(den_name, ['(QNM_omega^2 - (' w0_expr ')^2 - j*QNM_omega*(' gam_expr '))']);
    v.set(eps_name, ['(' eps_inf_expr ')*(1 - (' wp_expr ')^2/' den_name ')']);

    % Exact Sauvan frequency derivatives
    v.set('d_weps_xx', ['epsilon0_const*(' eps_inf_expr ')*(1 + (' wp_expr ')^2*(QNM_omega^2 + (' w0_expr ')^2)/(' den_name '^2))']);
    v.set('d_weps_yy', 'd_weps_xx');
    v.set('d_weps_zz', 'd_weps_xx');
    v.set('d_weps_xy', '0'); v.set('d_weps_xz', '0'); v.set('d_weps_yz', '0');

    v.set('d_wmu_xx', 'mu0_const'); v.set('d_wmu_yy', 'mu0_const'); v.set('d_wmu_zz', 'mu0_const');
    v.set('d_wmu_xy', '0'); v.set('d_wmu_xz', '0'); v.set('d_wmu_yz', '0');

    mat = comp.material.create(['mat_' tagPrefix], 'Common');
    mat.selection.named(selName);
    mat.label(['Pure-emw Dispersive Material: ' tagPrefix]);
    mat.propertyGroup('def').set('relpermeability', {'1' '0' '0' '0' '1' '0' '0' '0' '1'});
    if is_pure_drude
        sig_expr = ['epsilon0_const*(' eps_inf_expr ')*(' wp_expr ')^2/(j*QNM_omega + (' gam_expr '))'];
        mat.propertyGroup('def').set('relpermittivity', {eps_inf_expr '0' '0' '0' eps_inf_expr '0' '0' '0' eps_inf_expr});
        mat.propertyGroup('def').set('electricconductivity', {sig_expr '0' '0' '0' sig_expr '0' '0' '0' sig_expr});
    else
        mat.propertyGroup('def').set('relpermittivity', {eps_name '0' '0' '0' eps_name '0' '0' '0' eps_name});
        mat.propertyGroup('def').set('electricconductivity', {'0' '0' '0' '0' '0' '0' '0' '0' '0'});
    end
end
