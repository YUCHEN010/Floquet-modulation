% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   dual_pml_add_params.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Registers global causal second-order dual Lorentz-Drude absorber
%   parameters and QNM_omega = lambda/(-j) (COMSOL e^{+j*omega*t}) on a
%   COMSOL 6.4 model.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function dual_pml_add_params(model, opts)
    if nargin < 2, opts = struct(); end
    kappa_max     = get_opt(opts, 'kappa_max',     3.5);
    sigma_factor  = get_opt(opts, 'sigma_factor', 20.0);  % sigma_max = sigma_factor * c_const / tpml
    f_gam_pml_THz = get_opt(opts, 'f_gam_pml_THz', 25000.0); % 25 PHz overdamped dual-LD cutoff
    f_0_pml_THz   = get_opt(opts, 'f_0_pml_THz',     0.2);   % 0.2 THz regular low-freq anchor
    f_norm_THz    = get_opt(opts, 'f_norm_THz',   1000.0);   % Scaling freq for COMSOL AD stability

    model.param.set('kappa_max',   sprintf('%.12g', kappa_max),           'Dual-LD PML max real stretch');
    model.param.set('sigma_max',   sprintf('%.12g*c_const/tpml', sigma_factor), 'Dual-LD PML max conductivity [rad/s]');
    model.param.set('f_gam_pml',   sprintf('%.12g [THz]', f_gam_pml_THz), 'Dual-LD PML damping cutoff');
    model.param.set('f_0_pml',     sprintf('%.12g [THz]', f_0_pml_THz),   'Dual-LD PML low-freq anchor');
    model.param.set('gamma_pml',   '2*pi*f_gam_pml',                      'Dual-LD PML damping rate [rad/s]');
    model.param.set('omega_0_pml', '2*pi*f_0_pml',                        'Dual-LD PML anchor angular freq [rad/s]');
    model.param.set('w_norm_pml',  sprintf('2*pi*%.12g [THz]', f_norm_THz), 'Dimensionless scaling freq for AD');

    var_g = model.variable.create('var_g');
    var_g.set('QNM_omega', '(lambda/(-j)) [rad/s]', 'Complex angular frequency under COMSOL e^{+j*omega*t}');
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
