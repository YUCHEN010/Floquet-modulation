% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   compute_multilayer_bg_field.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Exact analytical 3-layer Fresnel transfer-matrix solver for the
%   standing-wave background electric field E_bg(r, omega) inside the top
%   layer (z >= 0) above a dielectric-spacer / dispersive-metal mirror
%   multilayer stack under oblique TM or TE plane-wave illumination.
%
%   Replaces external MAN 8.3 getAlpha() for the silver nanocube-on-mirror
%   benchmark (Figs. 5 and 12) to keep FUSION 100% self-contained!
%
%   Convention: COMSOL / FUSION harmonic e^{+i*omega*t} convention:
%     - Downward incident wave in Layer 1 (air, eps1 = 1) propagates along
%       k_in = k0 * (sin(theta)*cos(phi), sin(theta)*sin(phi), -cos(theta))
%       with spatial phase exp(-i * k_in . r) (and zero phase at z = zin).
%     - Layer 1: z > 0             (eps1 = 1.0, air)
%     - Layer 2: -t_gap < z < 0    (eps2 = 2.25, dielectric spacer)
%     - Layer 3: z < -t_gap        (eps3(omega), 2-pole Lorentz-Drude gold)
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function E_inc = compute_multilayer_bg_field(coord, omegav, cfg)
    c0 = 299792458.0;

    theta = cfg.theta_deg * pi / 180;
    phi   = cfg.phi_deg   * pi / 180;
    eps1  = cfg.eps1;
    eps2  = cfg.eps2;
    t_gap = cfg.t_gap;
    zin   = cfg.zin;
    pol   = lower(cfg.pol); % 'tm' or 'te'

    w  = reshape(omegav, 1, []);  % [1 x Nf]
    k0 = w / c0;

    % Layer 3 dispersive permittivity under e^{+i*omega*t} (Im[eps3] < 0 for passive metal)
    eps3 = cfg.eps3_fun(w);

    n1 = sqrt(eps1);
    kx = n1 * k0 * sin(theta) * cos(phi);
    ky = n1 * k0 * sin(theta) * sin(phi);
    kpar2 = kx.^2 + ky.^2;

    % Positive-propagating z-wavenumbers (Re[kz] >= 0, Im[kz] <= 0 under e^{+i*w*t - i*kz*z})
    kz1 = sqrt(eps1 * k0.^2 - kpar2);
    kz2 = sqrt(eps2 * k0.^2 - kpar2);
    kz3 = sqrt(eps3 .* k0.^2 - kpar2);
    % Enforce causal decay Im(kz) <= 0 for exp(-i*kz*|z|) -> exp(-|Im(kz)|*|z|) under e^{+i*w*t}
    kz2(imag(kz2) > 0) = -kz2(imag(kz2) > 0);
    kz3(imag(kz3) > 0) = -kz3(imag(kz3) > 0);

    if strcmp(pol, 'tm')
        % TM (p-polarized) Fresnel reflection coefficients (magnetic field H transverse)
        r12 = (eps2 .* kz1 - eps1 .* kz2) ./ (eps2 .* kz1 + eps1 .* kz2);
        r23 = (eps3 .* kz2 - eps2 .* kz3) ./ (eps3 .* kz2 + eps2 .* kz3);
    else
        % TE (s-polarized) Fresnel reflection coefficients
        r12 = (kz1 - kz2) ./ (kz1 + kz2);
        r23 = (kz2 - kz3) ./ (kz2 + kz3);
    end

    % Exact Airy total reflection coefficient at z = 0 interface
    phase_rt = exp(-2i * kz2 * t_gap);
    r_tot    = (r12 + r23 .* phase_rt) ./ (1 + r12 .* r23 .* phase_rt);

    % Coordinates [Npts x 1]
    x = reshape(coord(1, :), [], 1);
    y = reshape(coord(2, :), [], 1);
    z = reshape(coord(3, :), [], 1);

    % Lateral phase exp(-i*(kx*x + ky*y)) and vertical phases referenced to z = zin
    % Downward wave: exp(-i*kz1*(zin - z)); Upward reflected wave from z=0: exp(-i*kz1*(zin + z))
    ph_lat = exp(-1i * (x * kx + y * ky));
    ph_dn  = ph_lat .* exp(-1i * ((zin - z) * kz1));
    ph_up  = ph_lat .* exp(-1i * ((zin + z) * kz1)) .* r_tot;

    if strcmp(pol, 'tm')
        % TM unit electric polarization vectors for downward (-z) and upward (+z) waves
        % Plane of incidence unit vector u_par = (cos(phi), sin(phi), 0)
        % k_dn_hat = (sin(th)*cos(ph), sin(th)*sin(ph), -cos(th))
        % e_dn     = (cos(th)*cos(ph), cos(th)*sin(ph), +sin(th))  (k_dn . e_dn = 0)
        % e_up     = (-cos(th)*cos(ph), -cos(th)*sin(ph), +sin(th)) (continuous H_t with r_TM!)
        ct = cos(theta); st = sin(theta);
        cp = cos(phi);   sp = sin(phi);
        E_inc.x = (ct * cp) * (ph_dn - ph_up);
        E_inc.y = (ct * sp) * (ph_dn - ph_up);
        E_inc.z =  st       * (ph_dn + ph_up);
    else
        cp = cos(phi); sp = sin(phi);
        E_inc.x = (-sp) * (ph_dn + ph_up);
        E_inc.y = ( cp) * (ph_dn + ph_up);
        E_inc.z = zeros(size(ph_dn));
    end
end
