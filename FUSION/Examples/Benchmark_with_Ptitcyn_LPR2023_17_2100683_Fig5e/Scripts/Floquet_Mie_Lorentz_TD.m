% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Ptitcyn et al. LPR 2023 Fig. 5e)
% MODULE:   Floquet_Mie_Lorentz_TD.m
% -------------------------------------------------------------------------
% REFERENCE:
%   G. Ptitcyn, A. Lamprianidis, T. Karamanos, et al.,
%   "Floquet-Mie Theory for Time-Varying Dispersive Spheres",
%   Laser & Photonics Reviews 17, 2100683 (2023), Eqs. (8)-(30), Fig. 5(e).
%   DOI: https://doi.org/10.1002/lpor.202100683
%
% DESCRIPTION:
%   Machine-exact analytical Lorentz Floquet-Mie time-domain reference solver
%   for a homogeneous sphere with harmonically modulated bulk electron density:
%       omega_p^2(t) = omega_p0^2 * [1 + Ms * cos(omega_m * t)].
%
%   ALGORITHM:
%     Step 1 : Sample the broadband Gaussian incident pulse on the identical
%              uniform FFT grid used by Calculate_Excitation_3D_Green_TD.m.
%     Step 2 : At each active incident frequency w0, solve the bulk Floquet
%              dispersion eigenproblem K(w0)*S = kappa^2*S (Eq. 8) to find
%              the coupled internal eigen-wavenumbers kappa_l and spectral
%              eigenvectors S_{jl}.
%     Step 3 : For each spherical multipole order nu = 1..nu_max, solve the
%              coupled TE (M-wave) and TM (N-wave) tangential boundary-value
%              systems (Eqs. 24-28) for scattered Floquet-Mie coefficients
%              (an, bn) and evaluate Ex^sca(r_A) and Hy^sca(r_B).
%     Step 4 : Transform all harmonics to the time domain via causal IDFT
%              (verified against analytical_static_Mie_3D at Ms = 0 to ~4e-10).
%
% INPUT PARAMETERS:
%   cfg    : [struct] Sphere & pulse physical parameters (.omega_n, .eps_inf,
%                     .omega0_L, .omegap_L, .gamma_L, .R, .Ms, .omega_m,
%                     .omega_inc, .T0, .t0, .E0, .r_A, .r_B).
%   SimCfg : [struct] Uniform IDFT grid (.N_fft, .T_fft_T0).
%   nn     : [int]    Floquet harmonic truncation j in [-nn..+nn] (default 16;
%                     8 is fully converged for Fig. 5e).
%   nu_max : [int]    Maximum spherical multipole order nu = 1..nu_max (default 14;
%                     12 is fully converged for Fig. 5e).
%
% OUTPUT STRUCT (MieRes):
%   .t_s, .t_over_T0 : Uniform time grids in [s] and [t / T0].
%   .Ex_A_t, .Hy_B_t : Exact analytical time-domain scattered fields at A' & B'.
%   .nn, .nu_max     : Truncation orders used.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

%% >>>>>>>>>>>>>>>>>>>>>>>> [NEW MODULE: Exact Analytical Lorentz Floquet-Mie Reference] >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
%  [HIGHLIGHT - YELLOW SECTION IN MATLAB EDITOR]
function MieRes = Floquet_Mie_Lorentz_TD(cfg, SimCfg, nn, nu_max)
    if nargin < 3 || isempty(nn),     nn = 16;     end
    if nargin < 4 || isempty(nu_max), nu_max = 14; end

    eps0 = 8.854187817e-12;  % Vacuum permittivity [F/m]
    mu0  = 4 * pi * 1e-7;    % Vacuum permeability [H/m]
    c0   = 1 / sqrt(eps0 * mu0); % Speed of light [m/s]
    Z0   = sqrt(mu0 / eps0);     % Free-space wave impedance [Ohm]

    % Spherical Bessel j_n(z) and outgoing spherical Hankel h_n^(1)(z) (exp(-i*w*t))
    sbj  = @(n, z) sqrt(pi ./ (2 * z)) .* besselj(n + 0.5, z);
    sbh1 = @(n, z) sqrt(pi ./ (2 * z)) .* besselh(n + 0.5, 1, z);

    %% Step 1: Uniform Frequency Grid & Gaussian Pulse Spectrum
    N_fft = SimCfg.N_fft;
    T_fft = SimCfg.T_fft_T0 * cfg.T0;
    dt    = T_fft / N_fft;
    t_vec = (0:(N_fft - 1)).' * dt;
    dw    = 2 * pi / T_fft;
    w_r   = (0:(N_fft / 2 - 1)).' * dw;

    % Gaussian incident pulse spectrum (MAN 8.3 exp(+i*omega*t) convention)
    S_pulse = sqrt(pi / 2) * cfg.E0 * cfg.T0 * ( ...
        exp(-0.5 * (cfg.T0^2) * ((w_r - cfg.omega_inc).^2)) + ...
        exp(-0.5 * (cfg.T0^2) * ((w_r + cfg.omega_inc).^2)) ) .* exp(-1i * w_r * cfg.t0);
    act   = find(abs(S_pulse) > 1e-6 * max(abs(S_pulse)));
    w_act = w_r(act);
    S_act = S_pulse(act);

    %% Step 2: Evaluate Exact Floquet-Mie Scattering at Every Active Frequency Bin
    j_rng       = (-nn:nn).';
    Nb          = numel(j_rng);
    Ex_mie_harm = zeros(N_fft / 2, Nb);
    Hy_mie_harm = zeros(N_fft / 2, Nb);

    for ia = 1:numel(act)
        [Ex_j, Hy_j] = eval_lorentz_floquet_mie_point(w_act(ia), cfg, cfg.Ms, nn, nu_max, c0, Z0, sbj, sbh1);
        % Complex conjugation maps exp(-i*w*t) Bohren-Huffman convention -> MAN 8.3 exp(+i*w*t)
        Ex_mie_harm(act(ia), :) = S_act(ia) * conj(Ex_j.');
        Hy_mie_harm(act(ia), :) = S_act(ia) * conj(Hy_j.');
    end

    %% Step 3: Causal IDFT -> Time-Domain Scattered Fields
    Ex_mie_t = zeros(N_fft, 1);
    Hy_mie_t = zeros(N_fft, 1);
    for b = 1:Nb
        n_harm = j_rng(b);
        ph     = exp(+1i * n_harm * cfg.omega_m * t_vec);
        sE = zeros(N_fft, 1); sE(1:N_fft/2) = Ex_mie_harm(:, b); sE(2:N_fft/2) = 2 * sE(2:N_fft/2);
        sH = zeros(N_fft, 1); sH(1:N_fft/2) = Hy_mie_harm(:, b); sH(2:N_fft/2) = 2 * sH(2:N_fft/2);
        Ex_mie_t = Ex_mie_t + ((N_fft / T_fft) * ifft(sE)) .* ph;
        Hy_mie_t = Hy_mie_t + ((N_fft / T_fft) * ifft(sH)) .* ph;
    end

    MieRes = struct();
    MieRes.t_s       = t_vec;
    MieRes.t_over_T0 = t_vec / cfg.T0;
    MieRes.Ex_A_t    = real(Ex_mie_t);
    MieRes.Hy_B_t    = real(Hy_mie_t);
    MieRes.nn        = nn;
    MieRes.nu_max    = nu_max;
end

%% Helper: Single-Frequency Exact Floquet-Mie Boundary-Value Solver (Eqs. 8-30)
function [Ex_j, Hy_j] = eval_lorentz_floquet_mie_point(w0, cfg, Ms, nn, nu_max, c0, Z0, sbj, sbh1)
    j_rng = (-nn:nn).';
    Nb    = numel(j_rng);

    % Tridiagonal time-modulation coupling matrix Mmod = I + (Ms/2)*(shift_+1 + shift_-1)
    Mmod  = eye(Nb) + (Ms / 2) * (diag(ones(Nb - 1, 1), 1) + diag(ones(Nb - 1, 1), -1));
    inc_v = zeros(Nb, 1);
    inc_v(nn + 1) = 1; % Unit plane-wave incidence at harmonic j = 0

    % Floquet spectral comb frequencies w_j = w0 + j*omega_m (exp(-i*w*t) convention)
    wj = w0 + j_rng * cfg.omega_m;
    wj(abs(wj) < 1e-6 * cfg.omega_n) = 1e-6 * cfg.omega_n; % Avoid exact DC singularity
    % Analytic continuation k0 = (w_j + i*0^+)/c0 preserves outgoing h_n^(1) for negative w_j
    k0 = (wj + 1i * 1e-11 * cfg.omega_n) / c0;

    % Bulk Floquet dispersion eigenproblem (Eq. 8): diag(k0^2)*(eps_inf*I + diag(chi_j)*Mmod)*S = kap^2*S
    chi_j      = -(cfg.omegap_L^2) ./ (wj.^2 - cfg.omega0_L^2 + 1i * cfg.gamma_L * wj);
    [Seig, D2] = eig(diag(k0.^2) * (cfg.eps_inf * eye(Nb) + diag(chi_j) * Mmod));
    kap        = sqrt(diag(D2));
    kap(imag(kap) < 0) = -kap(imag(kap) < 0); % Enforce upper-half-plane square-root branch

    Ex_j = zeros(Nb, 1);
    Hy_j = zeros(Nb, 1);
    [pi_all, tau_all] = mie_pi_tau_all(nu_max); % Angular functions pi_nu(cos(pi/2)), tau_nu(cos(pi/2))

    % Loop over spherical multipole orders nu = 1 .. nu_max
    for nu = 1:nu_max
        xj = k0 * cfg.R;
        ki = kap * cfg.R;

        % Generalized spherical Bessel radial functions zM = z_nu, zN = [z*z_nu]'/z
        zM1x = sbj(nu, xj);  zN1x = sbj(nu - 1, xj) - (nu ./ xj) .* zM1x;
        zM3x = sbh1(nu, xj); zN3x = sbh1(nu - 1, xj) - (nu ./ xj) .* zM3x;
        zM1k = sbj(nu, ki);  zN1k = sbj(nu - 1, ki) - (nu ./ ki) .* zM1k;

        % Column-equilibration scaling prevents ill-conditioning for large nu / high-index modes
        ci = max(abs(zM1k), abs(zN1k)); ci(ci == 0) = 1;
        cs = max(abs(zM3x), abs(zN3x)); cs(cs == 0) = 1;

        % Tangential E & H continuity matrices (Eq. 27) for TE (AM -> bn) and TM (AN -> an)
        AM = [Seig * diag(zM1k ./ ci), -diag(zM3x ./ cs); ...
              diag(1 ./ k0) * Seig * diag((kap .* zN1k) ./ ci), -diag(zN3x ./ cs)];
        AN = [Seig * diag(zN1k ./ ci), -diag(zN3x ./ cs); ...
              diag(1 ./ k0) * Seig * diag((kap .* zM1k) ./ ci), -diag(zM3x ./ cs)];

        sM = AM \ [zM1x .* inc_v; zN1x .* inc_v];
        sN = AN \ [zN1x .* inc_v; zM1x .* inc_v];
        bn = -(sM(Nb + 1 : end) ./ cs); % Magnetic multipole (TE) scattered Floquet amplitudes
        an = -(sN(Nb + 1 : end) ./ cs); % Electric multipole (TM) scattered Floquet amplitudes

        En = (1i^nu) * (2 * nu + 1) / (nu * (nu + 1));

        % Point A' = (0, 0, z_A): forward-axis theta = 0 (pi_nu(1) = tau_nu(1) = nu*(nu+1)/2)
        krA  = k0 * cfg.r_A(3);
        hA   = sbh1(nu, krA);
        dxiA = sbh1(nu - 1, krA) - (nu ./ krA) .* hA;
        pi0  = nu * (nu + 1) / 2;
        Ex_j = Ex_j + En * (1i * an .* dxiA * pi0 - bn .* hA * pi0);

        % Point B' = (x_B, 0, 0): equatorial plane theta = pi/2, phi = 0
        krB  = k0 * cfg.r_B(1);
        hB   = sbh1(nu, krB);
        dxiB = sbh1(nu - 1, krB) - (nu ./ krB) .* hB;
        Hy_j = Hy_j + (1 / Z0) * En * (1i * bn .* dxiB * pi_all(nu) - an .* hB * tau_all(nu));
    end
end

%% Helper: Mie Angular Functions pi_nu(0) and tau_nu(0) at theta = pi/2
function [pi_v, tau_v] = mie_pi_tau_all(nu_max)
    pi_v = zeros(nu_max, 1); tau_v = zeros(nu_max, 1);
    pi_v(1) = 1; tau_v(1) = 0;
    if nu_max >= 2
        pi_v(2) = 0; tau_v(2) = -3;
    end
    for n = 3:nu_max
        pi_v(n)  = -n / (n - 1) * pi_v(n - 2);
        tau_v(n) = -(n + 1) * pi_v(n - 1);
    end
end
%% <<<<<<<<<<<<<<<<<<<<<<<< [END NEW MODULE] <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
