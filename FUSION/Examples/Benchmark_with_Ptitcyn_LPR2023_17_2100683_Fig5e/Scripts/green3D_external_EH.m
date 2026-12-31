% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Ptitcyn et al. LPR 2023 Fig. 5e)
% MODULE:   green3D_external_EH.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Exact 3D Free-Space Dyadic Green's Function propagator that computes
%   scattered external electromagnetic fields from the internal polarization
%   density P(r', omega) sampled on quarter-sphere Gauss quadrature points
%   (x >= 0, y >= 0, PEC on x = 0, PMC on y = 0), analytically unfolded to
%   all 4 azimuthal quadrants!
%
%   Time-harmonic convention: MAN 8.3 exp(+i*omega*t), where the outgoing
%   retarded scalar Green's function is g(R) = exp(-i*k*R) / (4*pi*R) for
%   all real/complex signed wavenumbers k = omega / c0.
%
%   Governing exterior radiation integrals:
%     E^sca(r) = (1/eps0) * int_{V_sph} g(R) * [ (k^2 - ik/R - 1/R^2)*P
%                                              + (-k^2 + 3ik/R + 3/R^2)*u*(u.P) ] dV'
%     H^sca(r) = c0 * int_{V_sph} g(R) * (k^2 - ik/R) * (u x P) dV'
%   where R = |r - r'| and u = (r - r') / R.
%
% INPUT PARAMETERS:
%   coord   : [3 x N_pts] Quarter-sphere Gauss quadrature coordinates [x; y; z] [m].
%   w_vol   : [1 x N_pts] Quarter-sphere Gauss volume weights [m^3].
%   Px,Py,Pz: [N_pts x nw] Internal polarization density P(r', omega) [C/m^2].
%   k_vec   : [nw x 1]    Free-space wavenumbers k = omega / c0 [1/m] (signed).
%   z_A     : [scalar]    z-coordinate of forward-axis E-field probe A = (0, 0, z_A) [m].
%   x_B     : [scalar]    x-coordinate of equatorial H-field probe B = (x_B, 0, 0) [m].
%
% OUTPUTS:
%   Ex_A    : [nw x 1]    Scattered x-component electric field Ex^sca(r_A, omega) [V/m].
%   Hy_B    : [nw x 1]    Scattered y-component magnetic field Hy^sca(r_B, omega) [A/m].
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function [Ex_A, Hy_B] = green3D_external_EH(coord, w_vol, Px, Py, Pz, k_vec, z_A, x_B)
    eps0 = 8.854187817e-12;  % Vacuum permittivity [F/m]
    mu0  = 4 * pi * 1e-7;    % Vacuum permeability [H/m]
    c0   = 1 / sqrt(eps0 * mu0); % Speed of light [m/s]

    k_vec = k_vec(:);
    nw    = numel(k_vec);
    w_vol = reshape(w_vol, [], 1); % [N_pts x 1] column volume weights

    x = coord(1, :).'; % [N_pts x 1] source x-coordinates in Q1 (x >= 0)
    y = coord(2, :).'; % [N_pts x 1] source y-coordinates in Q1 (y >= 0)
    z = coord(3, :).'; % [N_pts x 1] source z-coordinates

    %% Step 1: Geometry & Symmetry Unfolding for Point A = (0, 0, z_A)
    %  By PEC(x=0) & PMC(y=0) symmetry, all 4 quadrants contribute identically to Ex_sca(0,0,z_A)
    %  (exact 4x multiplier on the Q1 integral!).
    RxA   = -x;
    RyA   = -y;
    RzA   = z_A - z;
    RA    = sqrt(RxA.^2 + RyA.^2 + RzA.^2); % [N_pts x 1] distances to probe A
    invRA = 1 ./ RA;
    uxA   = RxA .* invRA;                   % Unit vector components u = (r_A - r') / R_A
    uyA   = RyA .* invRA;
    uzA   = RzA .* invRA;

    % Volume-weighted dipole moment elements P(r')*dV': [N_pts x nw]
    Px_w = Px .* w_vol;
    Py_w = Py .* w_vol;
    Pz_w = Pz .* w_vol;

    % Radial dyadic projection ux * (u . P) * dV'
    PdotRA_uxA = uxA .* (uxA .* Px_w + uyA .* Py_w + uzA .* Pz_w);

    %% Step 2: Geometry & Symmetry Unfolding for Point B = (x_B, 0, 0)
    %  Probe B lies on +x axis: Q1 & Q3 share distance R_+ = |r_B - (+x, +/-y, z)| (2x factor),
    %  while Q2 & Q4 share distance R_- = |r_B - (-x, +/-y, z)| (2x factor).
    %  - Q1 + Q3: (u_+ x P)_y = (-z*Px - (x_B - x)*Pz) / R_+
    Rp     = sqrt((x_B - x).^2 + y.^2 + z.^2);
    invRp  = 1 ./ Rp;
    RpxP_y = (-z .* Px_w - (x_B - x) .* Pz_w) .* invRp;

    %  - Q2 + Q4: under x -> -x (PEC on x=0), Px -> +Px, Pz -> -Pz, so (u_- x P)_y flips Pz sign
    Rm     = sqrt((x_B + x).^2 + y.^2 + z.^2);
    invRm  = 1 ./ Rm;
    RmxP_y = (-z .* Px_w + (x_B + x) .* Pz_w) .* invRm;

    %% Step 3: Batched Vectorized Evaluation Over All Frequency Samples
    Ex_A  = zeros(nw, 1);
    Hy_B  = zeros(nw, 1);
    batch = 64; % Frequency batch size (balances BLAS efficiency and RAM footprint)

    for i1 = 1:batch:nw
        i2 = min(i1 + batch - 1, nw);
        kb = k_vec(i1:i2).'; % [1 x nb] row of wavenumbers

        % --- Probe A: Ex_sca including far-field (k^2), intermediate (-ik/R), and near-field (-1/R^2) terms
        gA  = exp(-1i * (RA * kb)) .* (invRA / (4*pi)); % [N_pts x nb]
        c1A = (kb.^2) - 1i * (invRA * kb) - (invRA.^2);
        c2A = -(kb.^2) + 3i * (invRA * kb) + 3 * (invRA.^2);
        Ex_A(i1:i2) = (4 / eps0) * sum(gA .* (c1A .* Px_w(:, i1:i2) + c2A .* PdotRA_uxA(:, i1:i2)), 1).';

        % --- Probe B: Hy_sca summing Q1+Q3 (2x) and Q2+Q4 (2x) exact curl-Green kernels
        gp  = exp(-1i * (Rp * kb)) .* (invRp / (4*pi));
        gm  = exp(-1i * (Rm * kb)) .* (invRm / (4*pi));
        cp  = (kb.^2) - 1i * (invRp * kb);
        cm  = (kb.^2) - 1i * (invRm * kb);
        Hy_B(i1:i2) = (2 * c0) * sum(gp .* cp .* RpxP_y(:, i1:i2) + gm .* cm .* RmxP_y(:, i1:i2), 1).';
    end
end
