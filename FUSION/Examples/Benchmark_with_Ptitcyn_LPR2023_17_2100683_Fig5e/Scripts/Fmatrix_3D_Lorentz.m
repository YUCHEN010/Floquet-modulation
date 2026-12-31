% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Ptitcyn et al. LPR 2023 Fig. 5e)
% MODULE:   Fmatrix_3D_Lorentz.m
% -------------------------------------------------------------------------
% REFERENCE:
%   G. Ptitcyn et al., Laser & Photonics Reviews 17, 2100683 (2023).
%   Y. Sun, S. Fan, and G. Hu, Phys. Rev. Lett. 136, 206903 (2026).
%
% DESCRIPTION:
%   Vectorized 3D Floquet-QNM Hamiltonian builder preserving the exact
%   Functions_for_time_modulation/Fmatrix.m formulation for a Lorentz sphere
%   with time-modulated plasma frequency:
%       omega_p^2(t) = omega_p0^2 * [1 + Ms * cos(Omega * t)].
%
%   In MAN 8.3 exp(+i*omega*t) convention, the off-diagonal harmonic coupling
%   block H1 (coupling harmonic n to n +/- 1) is computed via BLAS GEMM:
%       H1(i, j)  = +(i/2) * Ms * sym_factor * int_{V_sph/4} (J_i . E_j) dV
%       Hm1(i, j) = H1(i, j)
%   and the block-tridiagonal Floquet Hamiltonian HF has:
%       Diagonal block (row) : diag(omega_sub) + m_row * Omega * I,
%                              where m_row = -row + nF + 1 = -n (harmonic n in [-nF..+nF])
%       Super/Sub-diag blocks: +H1 / +Hm1.
%
% INPUT PARAMETERS:
%   QNM            : [struct] 3D static QNM struct from extract_3D_Sphere_Axisym_QNMs.m
%                    Fields used: .omega, .Ex/.Ey/.Ez, .Jx/.Jy/.Jz, .mesh_vol, .sym_factor.
%   Params         : [struct] Modulation parameters:
%                    .Mp        : [1]     Plasma-frequency modulation depth Ms (e.g., 0.9).
%                    .Omega     : [rad/s] Angular modulation frequency omega_m.
%                    .n_floquet : [int]   Harmonic truncation n in [-n_floquet..+n_floquet].
%   Target_Indices : [n_sub x 1] Retained static QNM indices (pos + neg conjugate twins).
%   doEig          : [bool]   Optional (default true). Set false to skip dense eig() and
%                             solve directly via exact Block-Thomas in Calculate_Excitation_3D_Green_TD.
%
% OUTPUT STRUCT (Floquet):
%   .HF_sparse     : [total_size x total_size] Sparse block-tridiagonal Floquet matrix.
%   .H0            : [n_sub x n_sub] Diagonal static eigenfrequency matrix diag(omega_sub).
%   .H1            : [n_sub x n_sub] Harmonic coupling block (passed directly to Block-Thomas).
%   .n_sub, .n_floquet, .total_size : Matrix block dimensions.
%   .has_eig       : [bool] True if dense bi-orthogonal eigenbasis (.VecsR, .VecsL, .omega_F) was computed.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
%   Standalone FUSION v3.0 (inspired by MAN 8.3, T. Wu et al., CPC 2023; zero external dependency).
% LICENSE: GNU GPL v3.0
% =========================================================================

function Floquet = Fmatrix_3D_Lorentz(QNM, Params, Target_Indices, doEig)
    if nargin < 4
        doEig = true;
    end
    n_sub = numel(Target_Indices); % Retained static QNMs (pos + neg twins)
    nF    = Params.n_floquet;      % Floquet harmonic cutoff
    Ms    = Params.Mp;             % Plasma-frequency modulation depth
    Omega = Params.Omega;          % Angular modulation frequency [rad/s]

    % Extract retained modal eigenfrequencies and internal (E, J) vectors on Gauss points
    omega_sub = QNM.omega(Target_Indices);
    Ex_sub    = QNM.Ex(Target_Indices, :);
    Ey_sub    = QNM.Ey(Target_Indices, :);
    Ez_sub    = QNM.Ez(Target_Indices, :);
    Jx_sub    = QNM.Jx(Target_Indices, :);
    Jy_sub    = QNM.Jy(Target_Indices, :);
    Jz_sub    = QNM.Jz(Target_Indices, :);
    w_vol     = reshape(QNM.mesh_vol, 1, []); % [1 x N_pts] quarter-sphere volume weights [m^3]
    sym_fac   = QNM.sym_factor;               % 4 for quarter-sphere PEC/PMC symmetry

    %% Step 1: Vectorized BLAS GEMM Assembly of Off-Diagonal Coupling Block H1
    %  H1(i, j) = +(i/2) * Ms * sym_fac * int_{V_sph/4} (J_i(r) . E_j(r)) dV
    Interaction = sym_fac * ( ...
        (Jx_sub .* w_vol) * Ex_sub.' + ...
        (Jy_sub .* w_vol) * Ey_sub.' + ...
        (Jz_sub .* w_vol) * Ez_sub.' );
    H1  = (1i / 2) * Ms * Interaction;
    Hm1 = H1;

    %% Step 2: Sparse Block-Tridiagonal Assembly of Global Floquet Matrix HF
    num_blocks = 2 * nF + 1;           % Harmonic blocks n = -nF..+nF
    total_size = num_blocks * n_sub;   % Total Floquet matrix dimension
    H0         = diag(omega_sub);

    % Preallocate COO triplet arrays (II, JJ, VV) for zero-reallocation sparse construction
    nnz_est = num_blocks * n_sub + 2 * (num_blocks - 1) * (n_sub^2);
    II  = zeros(nnz_est, 1);
    JJ  = zeros(nnz_est, 1);
    VV  = zeros(nnz_est, 1);
    ptr = 0;

    [r_idx, c_idx] = ndgrid(1:n_sub, 1:n_sub);
    r_idx  = r_idx(:);
    c_idx  = c_idx(:);
    H1_vec = H1(:);
    n2     = n_sub^2;

    for row = 1:num_blocks
        m_row = -row + nF + 1; % m_row = -n, so harmonic n = row - (nF + 1) in [-nF..+nF]
        off_r = (row - 1) * n_sub;

        % Diagonal block: diag(omega_sub) + m_row * Omega * I
        II(ptr + (1:n_sub)) = off_r + (1:n_sub).';
        JJ(ptr + (1:n_sub)) = off_r + (1:n_sub).';
        VV(ptr + (1:n_sub)) = omega_sub + m_row * Omega;
        ptr = ptr + n_sub;

        % Super-diagonal block (+1 harmonic coupling): +H1
        if row < num_blocks
            off_c = row * n_sub;
            II(ptr + (1:n2)) = off_r + r_idx;
            JJ(ptr + (1:n2)) = off_c + c_idx;
            VV(ptr + (1:n2)) = H1_vec;
            ptr = ptr + n2;
        end

        % Sub-diagonal block (-1 harmonic coupling): +Hm1 (= H1)
        if row > 1
            off_c = (row - 2) * n_sub;
            II(ptr + (1:n2)) = off_r + r_idx;
            JJ(ptr + (1:n2)) = off_c + c_idx;
            VV(ptr + (1:n2)) = H1_vec;
            ptr = ptr + n2;
        end
    end
    HF_sparse = sparse(II(1:ptr), JJ(1:ptr), VV(1:ptr), total_size, total_size);

    %% Step 3: Package Struct & Optional Bi-Orthogonal Eigendecomposition
    Floquet = struct();
    Floquet.HF_sparse     = HF_sparse;
    Floquet.H0            = H0;
    Floquet.H1            = H1;
    Floquet.SourceIndices = Target_Indices;
    Floquet.n_sub         = n_sub;
    Floquet.n_floquet     = nF;
    Floquet.total_size    = total_size;

    % Compute full bi-orthogonal eigensystem only when requested and matrix size is moderate
    if doEig && total_size <= 2400
        [VR_raw, D, VL_raw] = eig(full(HF_sparse));
        bi_norm = diag(VL_raw' * VR_raw);
        F_scale = 1 ./ sqrt(bi_norm);
        VR      = VR_raw .* (F_scale.');
        VL      = VL_raw .* (conj(F_scale).');
        Floquet.Vals      = D;
        Floquet.omega_F   = diag(D);
        Floquet.VecsR     = VR;
        Floquet.VecsL     = VL;
        Floquet.Gram_err  = max(max(abs(VL' * VR - eye(total_size))));
        Floquet.has_eig   = true;
    else
        Floquet.Vals      = [];
        Floquet.omega_F   = omega_sub; % Passive static reference poles
        Floquet.VecsR     = [];
        Floquet.VecsL     = [];
        Floquet.Gram_err  = NaN;
        Floquet.has_eig   = false;
    end
end
