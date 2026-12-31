% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   Calculate_Excitation.m  (Accelerated Excitation & Resolvent Solver)
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Computes the Floquet modal excitation amplitudes (ALM, ANA), extinction
%   cross section, and modal overlap Gram matrices (S_mat, P_mat).
%   Automatically synchronizes with Fmatrix's negative-frequency conjugate-
%   twin pairing (Floquet_Res.auto_paired) and supports both dense spectral
%   resolvent and sparse direct resolvent solves.
%
%   Derived from MAN (Modal Analysis of Nanoresonators, v8.3) by
%   T. Wu, D. Arrivault, W. Yan, and P. Lalanne (CPC 284, 108627, 2023).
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

function Excitation = Calculate_Excitation(QNM, Target_Indices, Comp, Mat, Phy, Floquet_Res, Params, E_inc)
    verbose = ~isfield(Params, 'verbose') || logical(Params.verbose);

    if max(Target_Indices) > length(QNM.omega)
        error('Calculate_Excitation:IndexOutOfBounds', 'Target_Indices exceeds length(QNM.omega).');
    end

    Target_Indices = Target_Indices(:).';
    QNM_Sub.omega  = reshape(QNM.omega(Target_Indices), [], 1);
    QNM_Sub.eps    = reshape(QNM.eps(Target_Indices),   [], 1);

    field_list = {'Ex','Ey','Ez','Jx','Jy','Jz','Px','Py','Pz'};
    for i = 1:length(field_list)
        f = field_list{i};
        if isfield(QNM, f)
            QNM_Sub.(f) = QNM.(f)(Target_Indices, :);
        end
    end

    % Synchronize conjugate-twin pairing with Fmatrix (respecting auto_paired guard)
    if isfield(Floquet_Res, 'auto_paired')
        do_pair = logical(Floquet_Res.auto_paired);
    else
        do_pair = isfield(Floquet_Res, 'include_conj') && logical(Floquet_Res.include_conj) ...
                  && ~any(real(QNM_Sub.omega) < 0);
    end
    use_sparse = isfield(Floquet_Res, 'use_sparse') && logical(Floquet_Res.use_sparse);

    if do_pair
        QNM_Sub.omega = [QNM_Sub.omega; -conj(QNM_Sub.omega)];
        QNM_Sub.eps   = [QNM_Sub.eps;    conj(QNM_Sub.eps)];
        for i = 1:length(field_list)
            f = field_list{i};
            if isfield(QNM_Sub, f)
                QNM_Sub.(f) = [QNM_Sub.(f); conj(QNM_Sub.(f))];
            end
        end
    end

    if verbose
        fprintf('  [Excitation] Computing modal excitation & overlaps (%d QNMs x %d freqs)...\n', ...
            length(QNM_Sub.omega), length(Comp.omegav));
    end

    % 1. Incident power flux S0
    S0 = 0.5 * norm(Comp.E)^2 * sqrt(Mat.eps_b * Phy.epsilon0 / Phy.mu0);
    Excitation.S0 = S0;

    s_modes    = length(QNM_Sub.omega);
    n_floquet  = Params.n_floquet;
    n_modes    = (2 * n_floquet + 1) * s_modes;
    omega_v    = reshape(Comp.omegav, 1, []);
    n_freqs    = length(omega_v);
    sym_factor = QNM.sym_factor;

    w_vol = reshape(QNM.mesh_vol, 1, []);
    has_z = isfield(QNM_Sub, 'Ez') && isfield(E_inc, 'z');

    % Ensure double precision for BLAS GEMM if E_inc was cached as single
    Ex_inc = double(E_inc.x);
    Ey_inc = double(E_inc.y);

    % 2. Batched spatial overlap integrals: <QNM_m | E_inc> & <QNM_m | conj(E_inc)>
    Ewx = QNM_Sub.Ex .* w_vol;
    Ewy = QNM_Sub.Ey .* w_vol;
    E_int0_mat = sym_factor * (Ewx * Ex_inc + Ewy * Ey_inc);
    E_intc     = sym_factor * (Ewx * conj(Ex_inc) + Ewy * conj(Ey_inc));
    if has_z
        Ez_inc = double(E_inc.z);
        Ewz = QNM_Sub.Ez .* w_vol;
        E_int0_mat = E_int0_mat + sym_factor * (Ewz * Ez_inc);
        E_intc     = E_intc     + sym_factor * (Ewz * conj(Ez_inc));
    end

    % Vectorized Floquet driving source RHS [n_modes x n_freqs]
    wm_chi_disp  = QNM_Sub.omega .* (QNM_Sub.eps - Mat.eps_inf);
    E_int_coeff0 = -Phy.epsilon0 * (omega_v * (Mat.eps_inf - Mat.eps_b) + wm_chi_disp);
    E_int_coeff1 = -0.5 * Params.Mp * Phy.epsilon0 * wm_chi_disp;
    E_intc_coeff = E_int_coeff0;

    RHS = zeros(n_modes, n_freqs);
    idx_m1 = (n_floquet - 1) * s_modes + (1:s_modes);
    idx_0  =  n_floquet      * s_modes + (1:s_modes);
    idx_p1 = (n_floquet + 1) * s_modes + (1:s_modes);

    RHS(idx_m1, :) = E_int_coeff1 .* E_int0_mat;
    RHS(idx_0,  :) = E_int_coeff0 .* E_int0_mat;
    RHS(idx_p1, :) = E_int_coeff1 .* E_int0_mat;

    % 3. Solve Floquet modal amplitudes ANA
    if use_sparse
        HF_sp = Floquet_Res.HF_sparse;
        I_sp  = speye(n_modes);
        ANA   = zeros(n_modes, n_freqs);
        for iw = 1:n_freqs
            ANA(:, iw) = (omega_v(iw) * I_sp - HF_sp) \ RHS(:, iw);
        end
        Excitation.ALM = [];
        Excitation.ANA = ANA;
    else
        f_omega        = diag(Floquet_Res.Vals);
        ResMatrix      = 1 ./ (omega_v - f_omega(:));
        Excitation.ALM = (Floquet_Res.VecsL' * RHS) .* ResMatrix;
        Excitation.ANA = Floquet_Res.VecsR * Excitation.ALM;
    end

    % n = 0 extinction cross section
    Excitation.ANA0     = Excitation.ANA(idx_0, :);
    Excitation.extmodes = (0.5 / S0) * imag(Excitation.ANA0 .* E_intc_coeff .* E_intc);
    Excitation.ext      = (0.5 / S0) * imag(sum(Excitation.ANA0 .* E_intc_coeff .* E_intc, 1));

    % 4. Vectorized spatial Gram matrices S_mat & P_mat (single BLAS GEMM)
    wD4 = w_vol .* reshape(QNM.D_4, 1, []);
    Excitation.S_mat = sym_factor * ((QNM_Sub.Jx .* wD4) * QNM_Sub.Jx' + (QNM_Sub.Jy .* wD4) * QNM_Sub.Jy');
    if isfield(QNM_Sub, 'Jz')
        Excitation.S_mat = Excitation.S_mat + sym_factor * ((QNM_Sub.Jz .* wD4) * QNM_Sub.Jz');
    end

    wD3 = w_vol .* reshape(QNM.D_3, 1, []);
    if any(wD3 ~= 0)
        Excitation.P_mat = sym_factor * ((QNM_Sub.Px .* wD3) * QNM_Sub.Px' + (QNM_Sub.Py .* wD3) * QNM_Sub.Py');
        if isfield(QNM_Sub, 'Pz')
            Excitation.P_mat = Excitation.P_mat + sym_factor * ((QNM_Sub.Pz .* wD3) * QNM_Sub.Pz');
        end
    else
        Excitation.P_mat = zeros(s_modes, s_modes);
    end
end
