% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   Fmatrix.m  (Accelerated Core Floquet-QNM Hamiltonian Solver)
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Builds and solves the Floquet-QNM effective Hamiltonian HF for a
%   time-modulated dispersive resonator.
%   Derived from MAN (Modal Analysis of Nanoresonators, v8.3) by
%   T. Wu, D. Arrivault, W. Yan, and P. Lalanne (CPC 284, 108627, 2023).
%
% KEY UPGRADES IN v2.0 (PRE EX12592 Revision):
%   1. Negative-frequency conjugate-twin QNMs ENABLED BY DEFAULT
%      (Params.include_conj = true): automatically pairs every positive-
%      frequency static QNM (omega_m, E_m, J_m) with its exact reality-
%      symmetry twin (-conj(omega_m), conj(E_m), conj(J_m)) at ZERO extra
%      COMSOL cost, exploiting exact 2x2 block-conjugate symmetry
%      H1 = [A, B; -B*, -A*] (Appendix G.2, Eqs. (28)-(29)).
%   2. Auto-guard prevents double-pairing if Target_Indices already
%      contains negative-frequency modes.
%   3. Vectorized BLAS GEMM for H1, sparse Kronecker block-tridiagonal
%      assembly for HF, O(N^2) column biorthonormalization, and optional
%      sparse direct resolvent mode (Params.use_sparse = true).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu
%   Hu's Group of Nanophotonics, School of EEE, NTU
%   Nanyang Technological University (NTU), Singapore
%   Email: ycsun068@gmail.com / YUCHEN010@e.ntu.edu.sg
%
% LICENSE:
%   GNU General Public License v3.0
% =========================================================================

function Floquet = Fmatrix(QNM, Params, Target_Indices)
% FMATRIX  Reduced-order Floquet-QNM Hamiltonian builder and eigensolver.
%
% Inputs:
%   QNM            : QNM struct (omega, Ex, Ey, Ez, Jx, Jy, Jz, mesh_vol, sym_factor)
%   Params         : .Mp, .Omega, .n_floquet
%                    .include_conj (logical, DEFAULT true)
%                      Auto-appends zero-cost negative-frequency conjugate twins
%                      (-conj(omega), conj(fields)) and exploits block symmetry
%                      H1 = [A, B; -B*, -A*] to halve spatial integration cost.
%                    .use_sparse   (logical, DEFAULT false)
%                      Keeps HF sparse and skips dense O(N^3) eig() for fast
%                      sparse direct resolvent solving in Calculate_Excitation.
%                    .verbose      (logical, DEFAULT true)
%   Target_Indices : Selected static QNM indices (e.g. [idx1, idx2])
%
% Outputs:
%   Floquet        : Struct with Vals, VecsR, VecsL, HF_sparse, H1, SourceIndices,
%                    n_sub, total_size, include_conj, auto_paired, use_sparse

    verbose = ~isfield(Params, 'verbose') || logical(Params.verbose);

    if max(Target_Indices) > length(QNM.omega)
        error('Fmatrix:IndexOutOfBounds', 'Target_Indices exceeds length(QNM.omega).');
    end

    Target_Indices = Target_Indices(:).';
    n_sel = length(Target_Indices);

    QNM_Sub.omega = reshape(QNM.omega(Target_Indices), [], 1);
    field_list = {'Ex','Ey','Ez','Jx','Jy','Jz'};
    for i = 1:length(field_list)
        f = field_list{i};
        if isfield(QNM, f)
            QNM_Sub.(f) = QNM.(f)(Target_Indices, :);
        end
    end

    if ~isfield(QNM, 'mesh_vol'), error('Fmatrix:MissingField', 'QNM.mesh_vol is required.'); end
    Vol_vec = reshape(QNM.mesh_vol, 1, []);
    has_z = isfield(QNM_Sub, 'Ez') && isfield(QNM_Sub, 'Jz');

    % Default: negative-frequency conjugate twins ENABLED
    if isfield(Params, 'include_conj')
        include_conj = logical(Params.include_conj);
    else
        include_conj = true;
    end
    use_sparse = isfield(Params, 'use_sparse') && logical(Params.use_sparse);

    % Guard: if caller already included negative-frequency modes in Target_Indices,
    % do NOT append conjugate twins a second time.
    already_has_neg = any(real(QNM_Sub.omega) < 0);
    auto_paired     = include_conj && ~already_has_neg;

    Mp         = Params.Mp;
    Omega      = Params.Omega;
    n_floquet  = Params.n_floquet;
    sym_factor = QNM.sym_factor;
    pref       = (1i / 2) * Mp * sym_factor;

    % Weighted current matrices [n_sel x N_pts]
    Jwx = QNM_Sub.Jx .* Vol_vec;
    Jwy = QNM_Sub.Jy .* Vol_vec;
    if has_z, Jwz = QNM_Sub.Jz .* Vol_vec; end

    % Direct block A_ij = (i/2)*Mp*sym * int(J_i . E_j dV)
    A_blk = pref * (Jwx * QNM_Sub.Ex.' + Jwy * QNM_Sub.Ey.');
    if has_z
        A_blk = A_blk + pref * (Jwz * QNM_Sub.Ez.');
    end

    if auto_paired
        % Cross-frequency block B_ij = (i/2)*Mp*sym * int(J_i . conj(E_j) dV)
        B_blk = pref * (Jwx * QNM_Sub.Ex' + Jwy * QNM_Sub.Ey');
        if has_z
            B_blk = B_blk + pref * (Jwz * QNM_Sub.Ez');
        end
        % Exact block-conjugate symmetry: H1(-i,-j) = -conj(A_ij), H1(-i,+j) = -conj(B_ij)
        H1        = [A_blk, B_blk; -conj(B_blk), -conj(A_blk)];
        omega_eff = [QNM_Sub.omega; -conj(QNM_Sub.omega)];
        n_sub     = 2 * n_sel;
        if verbose
            fprintf('  [Fmatrix] Auto-paired negative-frequency conjugate twins: %d pos -> %d total QNMs (block symmetry H1=[A,B;-B*,-A*])\n', n_sel, n_sub);
        end
    else
        H1        = A_blk;
        omega_eff = QNM_Sub.omega;
        n_sub     = n_sel;
        if verbose
            if already_has_neg
                fprintf('  [Fmatrix] Explicit conjugate-paired basis detected: %d total QNMs.\n', n_sub);
            else
                fprintf('  [Fmatrix] Positive-frequency basis only (include_conj=false): %d QNMs.\n', n_sub);
            end
        end
    end
    Hm1 = H1;

    % Sparse Kronecker block-tridiagonal Floquet Hamiltonian HF
    num_blocks = 2 * n_floquet + 1;
    total_size = num_blocks * n_sub;

    m_vec  = (n_floquet : -1 : -n_floquet).'; % row 1 -> +nF, center -> 0, last -> -nF
    I_blk  = speye(num_blocks);
    I_sub  = speye(n_sub);
    S_up   = spdiags(ones(num_blocks, 1),  1, num_blocks, num_blocks);
    S_dn   = spdiags(ones(num_blocks, 1), -1, num_blocks, num_blocks);

    HF_sparse = kron(I_blk, spdiags(omega_eff, 0, n_sub, n_sub)) ...
              + kron(spdiags(m_vec * Omega, 0, num_blocks, num_blocks), I_sub) ...
              + kron(S_up, sparse(H1)) ...
              + kron(S_dn, sparse(Hm1));

    Floquet.HF_sparse     = HF_sparse;
    Floquet.H1            = H1;
    Floquet.omega_eff     = omega_eff;
    Floquet.n_sub         = n_sub;
    Floquet.total_size    = total_size;
    Floquet.SourceIndices = Target_Indices;
    Floquet.include_conj  = include_conj || already_has_neg;
    Floquet.auto_paired   = auto_paired;
    Floquet.use_sparse    = use_sparse;

    if use_sparse
        if verbose
            fprintf('  [Fmatrix] Assembled sparse HF (%d x %d, nnz=%d; skipping dense eig)\n', ...
                total_size, total_size, nnz(HF_sparse));
        end
        Floquet.Vals        = [];
        Floquet.VecsR       = [];
        Floquet.VecsL       = [];
        Floquet.Gram_Matrix = [];
    else
        if verbose
            fprintf('  [Fmatrix] Diagonalizing HF (%d x %d)...\n', total_size, total_size);
        end
        [VR_raw, D, VL_raw] = eig(full(HF_sparse));
        Floquet.Vals = D;

        % O(N^2) column biorthonormalization: VL' * VR = I
        bi_diag = sum(conj(VL_raw) .* VR_raw, 1);
        scale_r = 1 ./ sqrt(bi_diag);
        Floquet.VecsR = VR_raw .* scale_r;
        Floquet.VecsL = VL_raw .* conj(scale_r);
        Floquet.Gram_Matrix = [];
    end
end
