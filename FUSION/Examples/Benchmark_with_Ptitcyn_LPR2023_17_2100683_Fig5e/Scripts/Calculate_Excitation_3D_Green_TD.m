% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Ptitcyn et al. LPR 2023 Fig. 5e)
% MODULE:   Calculate_Excitation_3D_Green_TD.m
% -------------------------------------------------------------------------
% REFERENCE:
%   G. Ptitcyn et al., Laser & Photonics Reviews 17, 2100683 (2023), Fig. 5(e).
%   Y. Sun, S. Fan, and G. Hu, Phys. Rev. Lett. 136, 206903 (2026).
%
% DESCRIPTION:
%   Computes the broadband time-domain scattered external electromagnetic
%   fields of a 3D time-varying Lorentz sphere at:
%     - Point A' = (0, 0, z_A) : x_hat . E^sca(r_A, t)  [V/m]
%     - Point B' = (x_B, 0, 0) : y_hat . H^sca(r_B, t)  [A/m]
%
%   Extends Functions_for_time_modulation/Calculate_Excitation.m to broadband
%   time-domain pulse scattering in 5 stages:
%     Step 1 : Uniform frequency-grid sampling of the Gaussian pulse spectrum
%              (MAN 8.3 exp(+i*omega*t) convention, optional Bromwich shift eta).
%     Step 2 : Exact Floquet-QNM modal driving source RHS across harmonics {-1,0,+1}.
%     Step 3 : Exact Block-Thomas block-tridiagonal linear solver for
%              (w*I - HF) * a(w) = RHS (~5x faster & O(N^2) memory vs sparse LU,
%              algebraically identical to 1e-14).
%     Step 4 : Internal polarization density P_n(r', w) = sum_alpha a_{alpha,n}*P_alpha
%              (and J_n/(i*w_n) cross-check) propagated to external probes via the
%              exact 4-quadrant 3D Free-Space Dyadic Green's Function (green3D_external_EH).
%     Step 5 : Causal Inverse Discrete Fourier Transform (IDFT / IFFT) summing all
%              Floquet harmonics exp(+i*n*Omega*t) -> time-domain waveforms.
%
% INPUT PARAMETERS:
%   QNM            : [struct] 3D static QNM basis from extract_3D_Sphere_Axisym_QNMs.m.
%   Target_Indices : [n_sub x 1] Retained static QNM indices (+ and - twin pairs).
%   Floquet        : [struct] Floquet Hamiltonian from Fmatrix_3D_Lorentz.m.
%   Params         : [struct] Modulation parameters (.Mp, .Omega, .n_floquet).
%   cfg            : [struct] Sphere & pulse physical parameters (.omega_n, .eps_inf,
%                             .omega_inc, .T0, .t0, .E0, .r_A, .r_B).
%   SimCfg         : [struct] Uniform IDFT controls:
%                    .N_fft        : [int]  Number of uniform FFT bins (e.g., 2048).
%                    .T_fft_T0     : [1]    Total IDFT window in units of T0 (e.g., 35.0).
%                    .eta_override : [rad/s] Optional manual Bromwich shift (empty = auto).
%
% OUTPUT STRUCT (Res):
%   .t_s, .t_over_T0      : Time grids in [s] and normalized [t / T0].
%   .Ex_A_t, .Hy_B_t      : Time-domain external fields via modal P_n (primary).
%   .Ex_A_t_J, .Hy_B_t_J  : Time-domain external fields via modal J_n/(i*w_n) (check).
%   .eta                  : Bromwich shift used (0 for strictly passive systems).
%   .Ex_A_harm, .Hy_B_harm: Frequency-domain external field per harmonic [N_fft/2 x num_blocks].
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function Res = Calculate_Excitation_3D_Green_TD(QNM, Target_Indices, Floquet, Params, cfg, SimCfg)
    eps0 = 8.854187817e-12;  % Vacuum permittivity [F/m]
    mu0  = 4 * pi * 1e-7;    % Vacuum permeability [H/m]
    c0   = 1 / sqrt(eps0 * mu0); % Speed of light [m/s]

    n_sub      = Floquet.n_sub;       % Retained static QNMs (pos + neg twins)
    nF         = Floquet.n_floquet;   % Floquet harmonic cutoff
    num_blocks = 2 * nF + 1;          % Number of harmonic blocks (-nF..+nF)
    total_size = num_blocks * n_sub;  % Total Floquet state dimension

    % Unpack retained modal fields (E, P, J) and quarter-sphere Gauss quadrature
    omega_sub = QNM.omega(Target_Indices);
    eps_sub   = QNM.eps(Target_Indices);
    Ex_sub    = QNM.Ex(Target_Indices, :);
    Px_sub    = QNM.Px(Target_Indices, :);
    Py_sub    = QNM.Py(Target_Indices, :);
    Pz_sub    = QNM.Pz(Target_Indices, :);
    Jx_sub    = QNM.Jx(Target_Indices, :);
    Jy_sub    = QNM.Jy(Target_Indices, :);
    Jz_sub    = QNM.Jz(Target_Indices, :);
    w_vol     = reshape(QNM.mesh_vol, 1, []); % [1 x N_pts] volume weights [m^3]
    z_sph     = QNM.coord(3, :);              % [1 x N_pts] z-coordinates along propagation axis [m]
    sym_fac   = QNM.sym_factor;               % 4 (quarter-sphere PEC/PMC symmetry)

    %% Step 1: Uniform Frequency Grid & Gaussian Pulse Spectrum (MAN 8.3 exp(+i*w*t))
    %  In exp(+i*w*t) convention, passive modes have Im(omega) > 0. If any pole crosses
    %  Im(omega) < 0, automatically shift the contour to w_cplx = omega_r - i*eta.
    if Floquet.has_eig
        min_im_pole = min(imag(Floquet.omega_F));
    else
        min_im_pole = min(imag(omega_sub));
    end
    if isfield(SimCfg, 'eta_override') && ~isempty(SimCfg.eta_override)
        eta = SimCfg.eta_override;
    elseif min_im_pole < 0
        eta = abs(min_im_pole) + 0.005 * cfg.omega_n;
    else
        eta = 0.0; % Strictly passive/stable -> direct real-axis FFT!
    end
    fprintf('   -> Min Im(omega_F) = %+.3e rad/s (%.4f w_n) | Bromwich shift eta = %.3e\n', ...
        min_im_pole, min_im_pole / cfg.omega_n, eta);

    N_fft = SimCfg.N_fft;
    T_fft = SimCfg.T_fft_T0 * cfg.T0;  % Total IDFT period [s]
    dt    = T_fft / N_fft;             % Time step [s]
    t_vec = (0:(N_fft - 1)).' * dt;    % Uniform time grid [s]
    df    = 1 / T_fft;                 % Frequency spacing [Hz]
    dw    = 2 * pi * df;               % Angular frequency step [rad/s]

    % Positive-frequency half-grid (0 .. N_fft/2 - 1); real time signal recovered via 2*Re[IFFT]
    k_pos   = (0:(N_fft/2 - 1)).';
    omega_r = k_pos * dw;

    % Exact Fourier transform of Gaussian incident pulse (Ptitcyn et al. SI Eqs. 4-5):
    %   E_inc(r, t) = E0 * x_hat * exp(-(t - t0 - z/c0)^2 / (2*T0^2)) * cos(w_inc * (t - t0 - z/c0))
    w_cplx = omega_r - 1i * eta;
    S_pulse_all = sqrt(pi / 2) * cfg.E0 * cfg.T0 * ( ...
        exp(-0.5 * (cfg.T0^2) * ((w_cplx - cfg.omega_inc).^2)) + ...
        exp(-0.5 * (cfg.T0^2) * ((w_cplx + cfg.omega_inc).^2)) ) .* exp(-1i * w_cplx * cfg.t0);

    % Restrict Floquet linear solves strictly to spectral bins with > 1e-6 relative pulse amplitude
    peak_S     = max(abs(S_pulse_all));
    active_idx = find(abs(S_pulse_all) > 1e-6 * peak_S);
    n_act      = numel(active_idx);
    w_act      = w_cplx(active_idx);      % [n_act x 1] active frequencies [rad/s]
    S_act      = S_pulse_all(active_idx); % [n_act x 1] pulse spectral weights
    fprintf('   -> Uniform FFT grid: N_fft=%d, T_fft=%.1f T0, active incident bins=%d (w/w_n in [%.3f, %.3f])\n', ...
        N_fft, SimCfg.T_fft_T0, n_act, min(real(w_act))/cfg.omega_n, max(real(w_act))/cfg.omega_n);

    %% Step 2: Spatial Incident-Wave Overlap & Exact Floquet Driving Source RHS
    %  Matches Functions_for_time_modulation/Calculate_Excitation.m lines 95-101:
    %    c0   = -eps0 * omega_m * (eps(omega_m) - eps_inf)
    %    c+/-1 = 0.5 * Mp * c0   (harmonic driving on blocks n = -1, 0, +1)
    k_act   = w_act / c0;                                    % [n_act x 1]
    E_inc_x = exp(-1i * (z_sph.' * k_act.')) .* (S_act.');   % [N_pts x n_act]
    E_int0  = sym_fac * ((Ex_sub .* w_vol) * E_inc_x);       % [n_sub x n_act] BLAS GEMM overlap

    c0_vec   = -eps0 * (omega_sub .* (eps_sub - cfg.eps_inf));
    cpm1_vec = 0.5 * Params.Mp * c0_vec;

    RHS    = zeros(total_size, n_act);
    idx_m1 = (nF - 1) * n_sub + (1:n_sub); % Harmonic block n = -1
    idx_0  = (nF    ) * n_sub + (1:n_sub); % Harmonic block n =  0
    idx_p1 = (nF + 1) * n_sub + (1:n_sub); % Harmonic block n = +1

    RHS(idx_m1, :) = cpm1_vec .* E_int0;
    RHS(idx_0,  :) = c0_vec   .* E_int0;
    RHS(idx_p1, :) = cpm1_vec .* E_int0;

    %% Step 3: Solve Floquet-QNM Modal Amplitudes (w*I - HF) * ANA = RHS
    t_sol = tic;
    if Floquet.has_eig
        % Bi-orthogonal eigenmode resolvent (when dense eig() was precomputed)
        omega_F = Floquet.omega_F(:);
        w_row   = w_act.';
        ResMat  = 1 ./ (w_row - omega_F);
        ALM     = (Floquet.VecsL' * RHS) .* ResMat;
        ANA     = Floquet.VecsR * ALM;
        fprintf('   -> Solved via bi-orthogonal Floquet eigenmodes in %.2f s\n', toc(t_sol));
    else
        % Exact Block-Thomas algorithm for block-tridiagonal (w*I - HF) * x = RHS:
        %   Diagonal block b : diag(wk - omega_sub - m_blk(b)*Omega)
        %   Off-diag blocks  : H_off = -Floquet.H1
        % Algebraically identical to sparse '\' to 1e-14, ~5x faster and O(n_sub^2) memory!
        H_off = -Floquet.H1;
        ANA   = zeros(total_size, n_act);
        m_blk = -(1:num_blocks) + nF + 1;        % m_row = -n for block b = 1..num_blocks
        idx_d = (1:(n_sub + 1):(n_sub * n_sub)).'; % Linear indices of diagonal entries

        for k = 1:n_act
            wk     = w_act(k);
            r_blk  = reshape(RHS(:, k), n_sub, num_blocks);
            G_cell = cell(num_blocks - 1, 1);
            y_blk  = zeros(n_sub, num_blocks);

            % Block 1: A_1 is purely diagonal -> O(n_sub^2) division!
            inv_d1      = 1 ./ (wk - (omega_sub + m_blk(1) * Params.Omega));
            G_cell{1}   = inv_d1 .* H_off;
            y_blk(:, 1) = inv_d1 .* r_blk(:, 1);

            % Forward block elimination (b = 2 .. num_blocks)
            for b = 2:num_blocks
                db        = wk - (omega_sub + m_blk(b) * Params.Omega);
                Wb        = -H_off * G_cell{b - 1};
                Wb(idx_d) = Wb(idx_d) + db; % Schur complement block
                rhs_b     = r_blk(:, b) - H_off * y_blk(:, b - 1);
                if b < num_blocks
                    sol         = Wb \ [H_off, rhs_b]; % Joint LU solve for [G_b, y_b]
                    G_cell{b}   = sol(:, 1:n_sub);
                    y_blk(:, b) = sol(:, end);
                else
                    y_blk(:, b) = Wb \ rhs_b;
                end
            end

            % Backward block substitution (b = num_blocks-1 .. 1)
            x_blk                = zeros(n_sub, num_blocks);
            x_blk(:, num_blocks) = y_blk(:, num_blocks);
            for b = (num_blocks - 1):-1:1
                x_blk(:, b) = y_blk(:, b) - G_cell{b} * x_blk(:, b + 1);
            end
            ANA(:, k) = x_blk(:);
        end
        fprintf('   -> Solved via exact Block-Thomas Floquet resolvent (%d bins) in %.2f s\n', n_act, toc(t_sol));
    end
    A_tensor = reshape(ANA, [n_sub, num_blocks, n_act]);

    %% Step 4: Internal Polarization -> External Scattered Fields via 3D Free-Space Green's Function
    %  Evaluates both modal-P (primary) and modal-J/(i*w_n) (cross-check) in a single pass.
    Ex_A_harm_P = zeros(N_fft/2, num_blocks);
    Hy_B_harm_P = zeros(N_fft/2, num_blocks);
    Ex_A_harm_J = zeros(N_fft/2, num_blocks);
    Hy_B_harm_J = zeros(N_fft/2, num_blocks);

    for b = 1:num_blocks
        n_harm = b - (nF + 1);                  % Harmonic index n in [-nF..+nF]
        w_n    = w_act + n_harm * Params.Omega; % Sideband angular frequency w_n = w + n*Omega
        k_n    = w_n / c0;                      % Free-space wavenumber (signed for outgoing wave)

        Ab = reshape(A_tensor(:, b, :), n_sub, n_act);

        % (a) Direct modal polarization: P_n(r', w) = sum_alpha a_{alpha,n}(w) * P_alpha(r')
        Px_P = Px_sub.' * Ab;
        Py_P = Py_sub.' * Ab;
        Pz_P = Pz_sub.' * Ab;
        [Ex_A_bP, Hy_B_bP] = green3D_external_EH(QNM.coord, w_vol, Px_P, Py_P, Pz_P, k_n, cfg.r_A(3), cfg.r_B(1));
        Ex_A_harm_P(active_idx, b) = Ex_A_bP;
        Hy_B_harm_P(active_idx, b) = Hy_B_bP;

        % (b) Cross-check via modal current: P_n = J_n / (i * w_n)
        inv_iw = 1 ./ (1i * w_n.');
        inv_iw(abs(w_n) < 1e-6 * cfg.omega_n) = 0;
        Px_J = (Jx_sub.' * Ab) .* inv_iw;
        Py_J = (Jy_sub.' * Ab) .* inv_iw;
        Pz_J = (Jz_sub.' * Ab) .* inv_iw;
        [Ex_A_bJ, Hy_B_bJ] = green3D_external_EH(QNM.coord, w_vol, Px_J, Py_J, Pz_J, k_n, cfg.r_A(3), cfg.r_B(1));
        Ex_A_harm_J(active_idx, b) = Ex_A_bJ;
        Hy_B_harm_J(active_idx, b) = Hy_B_bJ;
    end

    %% Step 5: Causal Inverse Discrete Fourier Transform (IDFT / IFFT -> Time Domain)
    %  Uses one-sided positive-frequency doubling (2*s[k] for k >= 1) and takes real part
    %  of the sum over all Floquet harmonics exp(+i*n*Omega*t).
    Ex_A_t   = zeros(N_fft, 1); Hy_B_t   = zeros(N_fft, 1);
    Ex_A_t_J = zeros(N_fft, 1); Hy_B_t_J = zeros(N_fft, 1);

    for b = 1:num_blocks
        n_harm  = b - (nF + 1);
        phase_n = exp(+1i * n_harm * Params.Omega * t_vec);

        sEP = zeros(N_fft, 1); sEP(1:N_fft/2) = Ex_A_harm_P(:, b); sEP(2:N_fft/2) = 2 * sEP(2:N_fft/2);
        sHP = zeros(N_fft, 1); sHP(1:N_fft/2) = Hy_B_harm_P(:, b); sHP(2:N_fft/2) = 2 * sHP(2:N_fft/2);
        Ex_A_t = Ex_A_t + ((N_fft / T_fft) * ifft(sEP)) .* phase_n;
        Hy_B_t = Hy_B_t + ((N_fft / T_fft) * ifft(sHP)) .* phase_n;

        sEJ = zeros(N_fft, 1); sEJ(1:N_fft/2) = Ex_A_harm_J(:, b); sEJ(2:N_fft/2) = 2 * sEJ(2:N_fft/2);
        sHJ = zeros(N_fft, 1); sHJ(1:N_fft/2) = Hy_B_harm_J(:, b); sHJ(2:N_fft/2) = 2 * sHJ(2:N_fft/2);
        Ex_A_t_J = Ex_A_t_J + ((N_fft / T_fft) * ifft(sEJ)) .* phase_n;
        Hy_B_t_J = Hy_B_t_J + ((N_fft / T_fft) * ifft(sHJ)) .* phase_n;
    end

    exp_eta_t = exp(eta * t_vec);
    Ex_A_t    = real(exp_eta_t .* Ex_A_t);
    Hy_B_t    = real(exp_eta_t .* Hy_B_t);
    Ex_A_t_J  = real(exp_eta_t .* Ex_A_t_J);
    Hy_B_t_J  = real(exp_eta_t .* Hy_B_t_J);

    %% Step 6: Package Outputs
    Res = struct();
    Res.t_s       = t_vec;
    Res.t_over_T0 = t_vec / cfg.T0;
    Res.Ex_A_t    = Ex_A_t;
    Res.Hy_B_t    = Hy_B_t;
    Res.Ex_A_t_J  = Ex_A_t_J;
    Res.Hy_B_t_J  = Hy_B_t_J;
    Res.eta       = eta;
    Res.omega_r   = omega_r;
    Res.Ex_A_harm = Ex_A_harm_P;
    Res.Hy_B_harm = Hy_B_harm_P;
end
