% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Canos Valero et al. LPR 2026)
% MODULE:   Fmatrix_2D_Dielectric.m
% -------------------------------------------------------------------------
% REFERENCE:
%   A. Canos Valero et al., Laser & Photonics Reviews 20, e71318 (2026).
%   DOI: https://doi.org/10.1002/lpor.71318
%
% DESCRIPTION:
%   Assembles and diagonalizes the direct linear Floquet-QNM Hamiltonian HF
%   for a 2D non-dispersive dielectric cavity with time-modulated permittivity:
%       eps(t) = eps_u + eps_mod * sin(Omega * t + phi_mod)
%   using the EXACT (E, H) chain-rule formulation dividing out 1/eps(t):
%       eps0 * d/dt[eps(t) * E] = curl(H)
%   =>  eps0 * dE/dt = kappa(t) * curl(H) - eps0 * eta(t) * E,
%   where:
%       kappa(t)       = 1 / eps(t)           = sum_k kappa_k * exp(-i*k*Omega*t)
%       delta_kappa(t) = 1/eps(t) - 1/eps_u   = sum_k delta_kappa_k * exp(-i*k*Omega*t)
%       eta(t)         = dot(eps)(t) / eps(t) = sum_k eta_k * exp(-i*k*Omega*t).
%
%   Crucially, this formulation requires NO matrix inversion and captures:
%     (1) The exact eps-dependent DC renormalization of 1/eps(t):
%           delta_kappa_0(eps) = 1/sqrt(eps_u^2 - eps^2) - 1/eps_u
%     (2) All harmonic coupling blocks of both 1/eps(t) and dot(eps)/eps:
%           H^(k)_{a,b} = (eps_u^2 * delta_kappa_k * omega_b - i*eps_u*eta_k) * M_{a,b}
%           (HF)_{n,m}  = (Omega_0 - n*Omega*I)*delta_{n,m} + H^(n-m).
%
% INPUT PARAMETERS:
%   QNM            : [struct] 2D static QNM basis from extract_2D_OpenPTC_QNMs.m
%                    Fields used: .omega [N x 1], .Ez [N x N_pts], .mesh_vol [1 x N_pts],
%                                 .eps_u (static permittivity), .sym_factor (symmetry multiplier).
%   Params         : [struct] Temporal modulation controls:
%                    .eps_mod   : [1]     Permittivity modulation amplitude (e.g., 0, 0.472, 1.0).
%                    .Omega     : [rad/s] Angular modulation frequency (2*omega0 for parametric).
%                    .phi_mod   : [rad]   Modulation phase offset in sin(Omega*t + phi_mod).
%                    .n_floquet : [int]   Floquet harmonic cutoff n in [-n_floquet..+n_floquet].
%   Target_Indices : [n_sub x 1] Retained static QNM indices (MUST include + and - twin pairs!).
%
% OUTPUT STRUCT (Floquet):
%   .Vals, .omega_F       : Floquet quasi-eigenfrequencies (rad/s; Im > 0 indicates lasing gain).
%   .VecsR, .VecsL        : Bi-orthonormal right/left eigenvectors (VL' * VR = I).
%   .HF                   : Full [total_size x total_size] linear Floquet Hamiltonian.
%   .M_ovlp               : Static cavity overlap matrix M_{a,b} = eps0 * int E_a*E_b dS.
%   .kappa_k, .delta_kappa_k, .eta_k : Exact FFT Fourier coefficients of 1/eps(t) & dot(eps)/eps.
%   .de_p1, .de_m1        : Exact +/-1 harmonic Fourier weights of eps(t).
%   .Gram_err             : Bi-orthonormality accuracy check max|VL'*VR - I|.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function Floquet = Fmatrix_2D_Dielectric(QNM, Params, Target_Indices)
    eps0  = 8.854187817e-12; % Vacuum permittivity [F/m]
    eps_u = QNM.eps_u;       % Unmodulated static cavity permittivity (16)

    n_sub      = numel(Target_Indices);   % Number of retained static QNMs (pos + neg twins)
    nF         = Params.n_floquet;        % Harmonic truncation order
    num_blocks = 2 * nF + 1;              % Total Floquet blocks (n = -nF..+nF)
    total_size = num_blocks * n_sub;      % Dimension of Floquet matrix HF

    omega_sub = QNM.omega(Target_Indices);         % [n_sub x 1] static eigenfrequencies [rad/s]
    Ez_sub    = QNM.Ez(Target_Indices, :);         % [n_sub x N_pts] normalized cavity QNM fields
    w_area    = reshape(QNM.mesh_vol, 1, []);      % [1 x N_pts] 2D Gauss quadrature weights [m^2]
    sym_fac   = QNM.sym_factor;                    % Spatial symmetry factor (1 for full 2D cavity)

    %% Step 1: Exact Fourier Coefficients of kappa(t) = 1/eps(t) and eta(t) = dot(eps)/eps via FFT
    %  Fourier convention: f(t) = sum_k f_k * exp(-i*k*Omega*t)
    %    => f_k = (1/2pi) * int_0^{2pi} f(tau) * exp(+i*k*tau) dtau
    %  MATLAB's ifft(f_tau) computes (1/N_tau)*sum_j f(tau_j)*exp(+i*2pi*k*j/N_tau) = f_k exactly!
    N_tau    = 4096;                              % Fine phase grid over one modulation period [0, 2pi)
    tau      = (0:(N_tau - 1)) * (2*pi / N_tau);
    eps_tau  = eps_u + Params.eps_mod * sin(tau + Params.phi_mod);
    deps_tau = Params.eps_mod * Params.Omega * cos(tau + Params.phi_mod);

    kappa_tau = 1 ./ eps_tau;          % Instantaneous reciprocal permittivity 1/eps(t)
    eta_tau   = deps_tau ./ eps_tau;   % Instantaneous logarithmic derivative dot(eps)/eps

    kappa_fft = ifft(kappa_tau);
    eta_fft   = ifft(eta_tau);

    % Extract symmetric harmonic coefficients k in [-2*nF .. +2*nF] needed for HF_{n,m}
    max_k   = 2 * nF;
    k_list  = (-max_k):max_k;
    kappa_k = zeros(1, numel(k_list));
    eta_k   = zeros(1, numel(k_list));
    for idx = 1:numel(k_list)
        k = k_list(idx);
        if k >= 0
            kappa_k(idx) = kappa_fft(k + 1);
            eta_k(idx)   = eta_fft(k + 1);
        else
            kappa_k(idx) = kappa_fft(N_tau + k + 1);
            eta_k(idx)   = eta_fft(N_tau + k + 1);
        end
    end

    % Subtract static baseline 1/eps_u from DC component (k = 0) to isolate perturbation delta_kappa
    delta_kappa_k         = kappa_k;
    idx_k0                = max_k + 1;
    delta_kappa_k(idx_k0) = kappa_k(idx_k0) - (1 / eps_u);

    % Exact +/-1 harmonic Fourier coefficients of eps(t) = eps_u + de_p1*e^{-i*Omega*t} + de_m1*e^{+i*Omega*t}
    de_p1 = +(1i * Params.eps_mod / 2) * exp(-1i * Params.phi_mod);
    de_m1 = -(1i * Params.eps_mod / 2) * exp(+1i * Params.phi_mod);

    fprintf('   -> 1/eps(t) DC shift: kappa_0=%.8f vs 1/eps_u=%.8f (delta_kappa_0=%+.3e) | |eta_1|=%.3e rad/s\n', ...
        real(kappa_k(idx_k0)), 1/eps_u, real(delta_kappa_k(idx_k0)), abs(eta_k(idx_k0 + 1)));

    %% Step 2: Static Cavity Spatial Overlap Matrix & Chain-Rule Coupling Operators
    %  Unconjugated reciprocal inner product inside modulated cavity:
    %    M_{a,b} = eps0 * int_{V_cav} E_a(r) * E_b(r) dS   (computed via single BLAS GEMM)
    M_ovlp = sym_fac * eps0 * ((Ez_sub .* w_area) * Ez_sub.'); % [n_sub x n_sub]

    %  K_curl arises from kappa(t)*curl(H_b) = kappa(t)*(-i*omega_b*eps0*eps_u*E_b) (column-scaled by omega_b!)
    %  K_eta  arises from the chain-rule time-derivative term -eps0*eta(t)*E_b
    K_curl = (eps_u^2) * (M_ovlp .* (omega_sub.'));            % [n_sub x n_sub]
    K_eta  = (-1i * eps_u) * M_ovlp;                           % [n_sub x n_sub]

    %% Step 3: Assemble Direct Linear Floquet Hamiltonian HF
    %  Block (r, c) maps harmonic n_c -> n_r (n_r, n_c in [-nF..+nF]):
    %    (HF)_{n_r, n_c} = (Omega_0 - n_r*Omega*I)*delta_{n_r,n_c}
    %                      + delta_kappa_{n_r - n_c}*K_curl + eta_{n_r - n_c}*K_eta
    Omega0_blk = diag(omega_sub);

    HF_blocks = cell(num_blocks, num_blocks);
    for r = 1:num_blocks
        n_r = r - (nF + 1);
        for c = 1:num_blocks
            n_c    = c - (nF + 1);
            k_diff = n_r - n_c;
            dk     = delta_kappa_k(k_diff + max_k + 1);
            ek     = eta_k(k_diff + max_k + 1);
            blk    = dk * K_curl + ek * K_eta;
            if r == c
                blk = blk + Omega0_blk - (n_r * Params.Omega) * eye(n_sub);
            end
            HF_blocks{r, c} = blk;
        end
    end
    HF = cell2mat(HF_blocks);

    %% Step 4: Bi-Orthogonal Eigendecomposition (VL' * VR = I)
    %  Matches Floquet modulation/Functions_for_time_modulation/Fmatrix.m convention
    [VR_raw, D, VL_raw] = eig(HF);
    bi_norm = diag(VL_raw' * VR_raw);
    F_scale = 1 ./ sqrt(bi_norm);
    VR      = VR_raw .* (F_scale.');
    VL      = VL_raw .* (conj(F_scale).');

    %% Step 5: Package Output Struct
    Floquet = struct();
    Floquet.Vals          = D;
    Floquet.omega_F       = diag(D);
    Floquet.VecsR         = VR;
    Floquet.VecsL         = VL;
    Floquet.HF            = HF;
    Floquet.M_ovlp        = M_ovlp;
    Floquet.k_list        = k_list;
    Floquet.kappa_k       = kappa_k;
    Floquet.delta_kappa_k = delta_kappa_k;
    Floquet.eta_k         = eta_k;
    Floquet.de_p1         = de_p1;
    Floquet.de_m1         = de_m1;
    Floquet.max_k         = max_k;
    Floquet.SourceIndices = Target_Indices;
    Floquet.n_sub         = n_sub;
    Floquet.n_floquet     = nF;
    Floquet.Gram_err      = max(max(abs(VL' * VR - eye(total_size))));
end
