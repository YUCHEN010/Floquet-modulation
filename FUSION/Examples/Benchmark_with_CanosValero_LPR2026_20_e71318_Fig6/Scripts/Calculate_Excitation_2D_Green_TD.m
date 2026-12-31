% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Canos Valero et al. LPR 2026)
% MODULE:   Calculate_Excitation_2D_Green_TD.m
% -------------------------------------------------------------------------
% REFERENCE:
%   A. Canos Valero et al., Laser & Photonics Reviews 20, e71318 (2026), Fig. 6(c).
%   DOI: https://doi.org/10.1002/lpor.71318
%
% DESCRIPTION:
%   Computes the causal time-domain external electric field Ez(r_probe, t)
%   of a 2D time-modulated dielectric Open-PTC cavity via:
%     1. Uniform frequency sampling on a Bromwich contour omega = omega_r + i*eta
%        placed strictly above all Floquet poles (handling even unstable lasing!).
%     2. Exact modified chain-rule driving source RHS = -f(omega) derived from
%        the 1/eps(t) divided-out Maxwell equations with zero initial scattered
%        fields E_s(0+) = 0, H_s(0+) = 0:
%          (HF - omega*I) a(omega) = -f(omega),
%          f_{a,n}(w) = eps_u * [ (+w0*(eps_b*kappa_n - d_{n,0}) - i*eta_n)*ov_{a,+}*L_+(w)
%                               + (-w0*(eps_b*kappa_n - d_{n,0}) - i*eta_n)*ov_{a,-}*L_-(w) ].
%     3. Bi-orthogonal Floquet modal resolvent yielding internal amplitudes a_{a,n}(w).
%     4. Exact 2D Free-Space Green's Function exterior propagation:
%          G0(k_n |r_p - r'|) = (i/4) * H0^(1)(k_n |r_p - r'|).
%     5. Causal Inverse Discrete Fourier Transform (IDFT / FFT) + exp(+eta*t)
%        Bromwich factor -> time-domain total & scattered waveforms.
%
% INPUT PARAMETERS:
%   QNM            : [struct] 2D static QNM basis from extract_2D_OpenPTC_QNMs.m.
%   Target_Indices : [n_sub x 1] Retained static QNM indices (+ and - twin pairs).
%   Floquet        : [struct] Floquet Hamiltonian & eigensystem from Fmatrix_2D_Dielectric.m.
%   Params         : [struct] Modulation parameters (.eps_mod, .Omega, .phi_mod, .n_floquet).
%   SimCfg         : [struct] Excitation & IDFT settings:
%                    .omega0         : [rad/s] Incident carrier angular frequency.
%                    .E0             : [V/m]   Incident plane-wave amplitude.
%                    .phi0           : [rad]   Incident plane-wave initial phase.
%                    .r_probe        : [2x1 m] External probe position [x_p; y_p].
%                    .N_fft          : [int]   Number of uniform FFT bins.
%                    .T_fft          : [s]     Total IDFT time window.
%                    .f_band_max_THz : [THz]   Spectral cutoff for active frequency bins.
%                    .eta_min        : [rad/s] Minimum Bromwich shift Im(omega) > 0.
%                    .eta_margin     : [rad/s] Safety margin above max Im(omega_F).
%
% OUTPUT STRUCT (Res):
%   .t_s, .t_fs    : Time axis in [s] and [fs].
%   .Ez_sca_t      : Time-domain external scattered field at r_probe [V/m].
%   .Ez_inc_t      : Time-domain incident plane wave at r_probe [V/m].
%   .Ez_tot_t      : Total external field Ez_inc_t + Ez_sca_t [V/m].
%   .eta           : Actual Bromwich contour shift Im(omega) used [rad/s].
%   .max_im_pole   : Largest Im(omega_F) among all Floquet poles [rad/s].
%   .Ez_sca_harm   : Frequency-domain scattered field per Floquet harmonic [N_fft x num_blocks].
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function Res = Calculate_Excitation_2D_Green_TD(QNM, Target_Indices, Floquet, Params, SimCfg)
    eps0 = 8.854187817e-12;  % Vacuum permittivity [F/m]
    mu0  = 4 * pi * 1e-7;    % Vacuum permeability [H/m]
    c0   = 1 / sqrt(eps0 * mu0); % Speed of light [m/s]

    n_sub      = Floquet.n_sub;         % Number of retained static QNMs
    nF         = Floquet.n_floquet;     % Floquet harmonic truncation order
    num_blocks = 2 * nF + 1;            % Number of Floquet harmonic blocks (-nF..+nF)
    total_size = num_blocks * n_sub;    % Total Floquet state-space dimension

    % Unpack spatial cavity fields & 6-pt Dunavant Gauss quadrature data
    Ez_sub  = QNM.Ez(Target_Indices, :);    % [n_sub x N_pts] normalized QNM fields
    w_area  = reshape(QNM.mesh_vol, 1, []); % [1 x N_pts] Gauss quadrature area weights [m^2]
    x_cav   = QNM.coord(1, :);              % [1 x N_pts] cavity x-coordinates [m]
    y_cav   = QNM.coord(2, :);              % [1 x N_pts] cavity y-coordinates [m]
    eps_u   = QNM.eps_u;                    % Static cavity permittivity (16)
    eps_b   = QNM.eps_b;                    % Background permittivity (1)
    sym_fac = QNM.sym_factor;               % Spatial symmetry multiplier (1)

    % Unpack incident plane-wave & probe parameters
    omega0  = SimCfg.omega0;                % Incident angular frequency [rad/s]
    k0      = omega0 / c0;                  % Vacuum wavenumber [1/m]
    E0      = SimCfg.E0;                    % Incident amplitude [V/m]
    phi0    = SimCfg.phi0;                  % Incident initial phase [rad]
    r_probe = SimCfg.r_probe;               % [2 x 1] probe coordinates [m]

    % Unpack precomputed Fourier coefficients of 1/eps(t), dot(eps)/eps, and eps(t)
    kappa_k   = Floquet.kappa_k;
    eta_k     = Floquet.eta_k;
    max_k     = Floquet.max_k;
    de_p1     = Floquet.de_p1;
    de_m1     = Floquet.de_m1;
    get_kappa = @(k) kappa_k(k + max_k + 1);
    get_eta   = @(k) eta_k(k + max_k + 1);

    %% Step 1: Uniform Frequency Grid on Causal Bromwich Contour (omega = omega_r + i*eta)
    %  In exp(-i*omega*t) convention, passive poles have Im(omega_F) < 0 while lasing poles
    %  have Im(omega_F) > 0. Setting eta > max(0, max Im(omega_F)) guarantees strict causality
    %  and ensures Hankel functions H0^(1)(k_n R) decay exponentially with distance!
    max_im_pole = max(imag(Floquet.omega_F));
    eta         = max(SimCfg.eta_min, max_im_pole + SimCfg.eta_margin);
    fprintf('   -> Max Im(omega_F) = %+.3e rad/s | Bromwich shift eta = %.3e rad/s\n', ...
        max_im_pole, eta);

    N_fft = SimCfg.N_fft;
    T_fft = SimCfg.T_fft;
    dt    = T_fft / N_fft;               % Time step [s]
    t_vec = (0:(N_fft - 1)).' * dt;      % Uniform time grid [s]
    df    = 1 / T_fft;                   % Frequency resolution [Hz]
    dw    = 2 * pi * df;                 % Angular frequency step [rad/s]

    % Standard FFT frequency ordering [0, +1, ..., +N/2-1, -N/2, ..., -1]
    k_idx   = [0:(N_fft/2 - 1), (-N_fft/2):-1].';
    omega_r = k_idx * dw;

    % Retain only frequency bins within [-f_band_max_THz, +f_band_max_THz]
    active_mask = abs(omega_r) <= (2 * pi * SimCfg.f_band_max_THz * 1e12);
    active_idx  = find(active_mask);
    n_act       = numel(active_idx);
    omega_act   = omega_r(active_idx) + 1i * eta; % [n_act x 1] complex Bromwich frequencies

    %% Step 2: Spatial Overlaps with Incident Plane Wave E_inc = E_+ e^{-i*w0*t} + E_- e^{+i*w0*t}
    E_plus_spatial  = (E0 / 2) * exp(+1i * (k0 * x_cav + phi0)); % [1 x N_pts] positive-freq part
    E_minus_spatial = (E0 / 2) * exp(-1i * (k0 * x_cav + phi0)); % [1 x N_pts] negative-freq part

    ov_plus  = sym_fac * eps0 * ((Ez_sub .* w_area) * E_plus_spatial.');  % [n_sub x 1]
    ov_minus = sym_fac * eps0 * ((Ez_sub .* w_area) * E_minus_spatial.'); % [n_sub x 1]

    %% Step 3: Build Exact Modified Chain-Rule Driving Source RHS = -f(omega)
    %  Unilateral Laplace transforms of causal turn-on u(t)*exp(-/+ i*omega0*t):
    %    L_+(w) = i / (w - w0),   L_-(w) = i / (w + w0).
    %  Because E_s(0+) = 0 and H_s(0+) = 0, a(0+) = 0 and (HF - w*I)*a(w) = -f(w).
    w_row   = omega_act.';             % [1 x n_act]
    L_plus  = 1i ./ (w_row - omega0);  % [1 x n_act]
    L_minus = 1i ./ (w_row + omega0);  % [1 x n_act]

    RHS = zeros(total_size, n_act);
    for b = 1:num_blocks
        n_harm     = b - (nF + 1);                 % Harmonic index n in [-nF..+nF]
        idx_b      = (b - 1) * n_sub + (1:n_sub);  % Row slice in global Floquet vector
        kn         = get_kappa(n_harm);
        en         = get_eta(n_harm);
        bk_minus_d = eps_b * kn - (n_harm == 0);   % eps_b * kappa_n - delta_{n,0}

        % Chain-rule driving weights coupling both kappa_n and eta_n to E_+ and E_-
        c_plus  = eps_u * ( +omega0 * bk_minus_d - 1i * en );
        c_minus = eps_u * ( -omega0 * bk_minus_d - 1i * en );

        RHS(idx_b, :) = -( (c_plus * ov_plus) * L_plus + (c_minus * ov_minus) * L_minus );
    end

    %% Step 4: Solve Floquet-QNM Modal Amplitudes via Bi-Orthogonal Eigenbasis
    %  (HF - w*I) a(w) = RHS  =>  a(w) = VecsR * ( (VecsL' * RHS) ./ (omega_F - w) )
    Proj_RHS = Floquet.VecsL' * RHS;               % [total_size x n_act] BLAS GEMM projection
    omega_F  = Floquet.omega_F(:);                 % [total_size x 1] Floquet poles
    ResMat   = 1 ./ (omega_F - w_row);             % [total_size x n_act] resolvent denominator
    ALM      = Proj_RHS .* ResMat;
    ANA      = Floquet.VecsR * ALM;                % [total_size x n_act] = a_{alpha, n}(w)

    A_tensor = reshape(ANA, [n_sub, num_blocks, n_act]);

    %% Step 5: Assemble Contrast Polarization Coefficients C_{alpha, n}(w)
    %  Relative polarization contrast inside cavity:
    %    Delta_P_n^rel = (eps_u - eps_b)*E_{s,n} + de_p1*E_{s,n-1} + de_m1*E_{s,n+1} + Delta_eps_n*E_inc
    C_tensor = (eps_u - eps_b) * A_tensor;
    for b = 1:num_blocks
        if b > 1
            C_tensor(:, b, :) = C_tensor(:, b, :) + de_p1 * A_tensor(:, b - 1, :);
        end
        if b < num_blocks
            C_tensor(:, b, :) = C_tensor(:, b, :) + de_m1 * A_tensor(:, b + 1, :);
        end
    end

    %% Step 6: External Scattered Field via Exact 2D Free-Space Green's Function
    %  Propagates internal polarization to r_probe using G0(k_n R) = (i/4)*H0^(1)(k_n R).
    %  Processed in batches of 64 frequencies to keep memory footprint compact.
    R_vec = hypot(r_probe(1) - x_cav, r_probe(2) - y_cav); % [1 x N_pts] probe-to-cavity distances [m]
    Ez_w  = Ez_sub .* w_area;                              % [n_sub x N_pts] area-weighted QNM fields
    Ep_w  = E_plus_spatial  .* w_area;                     % [1 x N_pts]
    Em_w  = E_minus_spatial .* w_area;                     % [1 x N_pts]

    Ez_sca_harm_full = zeros(N_fft, num_blocks);
    batch_sz         = 64;

    for b = 1:num_blocks
        n_harm      = b - (nF + 1);
        omega_n_act = omega_act + n_harm * Params.Omega; % Shifted sideband frequency w_n = w + n*Omega
        k_n_act     = omega_n_act / c0;                  % Complex wavenumber (Im(k_n) = eta/c0 > 0)

        C_b      = reshape(C_tensor(:, b, :), n_sub, n_act);
        Ez_sca_b = zeros(n_act, 1);

        % Direct incident-wave contrast weight Delta_eps_n (nonzero only for n in {-1, 0, +1})
        if n_harm == 0
            deps_n = eps_u - eps_b;
        elseif n_harm == +1
            deps_n = de_p1;
        elseif n_harm == -1
            deps_n = de_m1;
        else
            deps_n = 0;
        end

        for i1 = 1:batch_sz:n_act
            i2    = min(i1 + batch_sz - 1, n_act);
            kb    = k_n_act(i1:i2);
            G_mat = (1i / 4) * besselh(0, 1, kb * R_vec); % [nb x N_pts] 2D Green's kernel

            % (a) Contribution from internal scattered QNM fields
            G_proj_modes = G_mat * Ez_w.';
            contrib_qnm  = (kb.^2) .* sum(G_proj_modes .* (C_b(:, i1:i2).'), 2);

            % (b) Direct contribution from incident field inside cavity (exact unilateral Laplace derivative)
            if abs(deps_n) > 0
                gp          = G_mat * Ep_w.';
                gm          = G_mat * Em_w.';
                kp_eff      = kb * ((+omega0 + n_harm * Params.Omega) / c0);
                km_eff      = kb * ((-omega0 + n_harm * Params.Omega) / c0);
                contrib_inc = deps_n * (kp_eff .* gp .* L_plus(i1:i2).' + km_eff .* gm .* L_minus(i1:i2).');
            else
                contrib_inc = 0;
            end

            Ez_sca_b(i1:i2) = contrib_qnm + contrib_inc;
        end

        Ez_sca_harm_full(active_idx, b) = Ez_sca_b;
    end

    %% Step 7: Causal Bromwich Inverse Discrete Fourier Transform (IDFT -> Time Domain)
    %  Sums each harmonic envelope via FFT (exp(-i*w*t) convention) modulated by exp(-i*n*Omega*t),
    %  then multiplies by the Bromwich contour factor exp(+eta*t) and takes real part.
    Ez_sca_t  = zeros(N_fft, 1);
    exp_eta_t = exp(eta * t_vec);

    for b = 1:num_blocks
        n_harm   = b - (nF + 1);
        env_n_t  = (1 / T_fft) * fft(Ez_sca_harm_full(:, b));
        Ez_sca_t = Ez_sca_t + env_n_t .* exp(-1i * n_harm * Params.Omega * t_vec);
    end
    Ez_sca_t = real(exp_eta_t .* Ez_sca_t);

    % Total external electric field at r_probe = incident plane wave + scattered field
    Ez_inc_t = E0 * cos(k0 * r_probe(1) - omega0 * t_vec + phi0);
    Ez_tot_t = Ez_inc_t + Ez_sca_t;

    %% Step 8: Package Time-Domain & Spectral Outputs
    Res = struct();
    Res.t_s         = t_vec;
    Res.t_fs        = t_vec * 1e15;
    Res.Ez_sca_t    = Ez_sca_t;
    Res.Ez_inc_t    = Ez_inc_t;
    Res.Ez_tot_t    = Ez_tot_t;
    Res.eta         = eta;
    Res.max_im_pole = max_im_pole;
    Res.omega_r     = omega_r;
    Res.Ez_sca_harm = Ez_sca_harm_full;
    Res.ANA_sample  = ANA;
end
