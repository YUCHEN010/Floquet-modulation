% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   Calculate_exchange.m  (Exact Product-Rule Spectral Energy Exchange)
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Computes the harmonic power exchange WJ, WP and ohmic absorption Pabs
%   across all Floquet sidebands n = -n_floquet ... +n_floquet using
%   vectorized Toeplitz BLAS GEMM and exact product-rule convolution.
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

function Exchange = Calculate_exchange(QNM, Target_Indices, Comp, Mat, Phy, Floquet_Res, Params, Excitation) %#ok<INUSD>
    n_freqs = length(Comp.omegav);
    nF      = Params.n_floquet;
    lnh     = 2 * nF + 1;
    step    = size(Excitation.S_mat, 1); % Auto-handles both standard & conjugate-paired QNMs

    exact_conv = true;
    if isfield(Params, 'exact_conv')
        exact_conv = logical(Params.exact_conv);
    end
    if isfield(Params, 'Mr')
        Mr = Params.Mr;
    else
        Mr = 0;
    end

    % Reshape ANA [lnh*step x n_freqs] -> Tensor [lnh x n_freqs x step]
    ANA_3D = permute(reshape(Excitation.ANA, step, lnh, n_freqs), [2, 3, 1]);

    % Frequency grid: fre(j, iw) = omega(iw) + (j - nF - 1)*Omega  [lnh x n_freqs]
    omega_row = reshape(Comp.omegav, 1, n_freqs);
    n_col     = (-nF : nF).';
    fre       = omega_row + n_col * Params.Omega;

    % --- 1. Fourier coefficients of f(t) = 1 / (1 + Mp*cos(t)) & Toeplitz matrix ---
    t = (0:2047) * (2*pi / 2048);
    mod_func = 1 ./ (1 + Params.Mp * cos(t));
    flistdy  = fftshift(fft(mod_func)) / length(t);
    mid      = floor(length(flistdy)/2) + 1;
    f_coeffs = flistdy(mid - 2*nF : mid + 2*nF).'; % [4*nF+1 x 1]
    Exchange.fcoeffs = repmat(f_coeffs, 1, n_freqs);

    T_f = toeplitz(f_coeffs(2*nF + 1 : -1 : 1), f_coeffs(2*nF + 1 : 4*nF + 1));

    % Batched convolution via single BLAS GEMM: [lnh x (n_freqs*step)]
    A_2D     = reshape(ANA_3D, lnh, n_freqs * step);
    Conv_J2D = T_f * A_2D;
    Conv_J3D = reshape(Conv_J2D, lnh, n_freqs, step);
    Exchange.conv = Conv_J3D;

    if exact_conv
        % Exact product-rule harmonic: sum_m f_{n-m} * (omega_m * A_m)
        wA_2D     = reshape(fre .* ANA_3D, lnh, n_freqs * step);
        Conv_wJ3D = reshape(T_f * wA_2D, lnh, n_freqs, step);
    else
        % Legacy approximation: omega_n * sum_m f_{n-m} * A_m
        Conv_wJ3D = fre .* Conv_J3D;
    end

    % Batched quadratic modal contraction
    Jint    = Excitation.S_mat;
    A_conj  = reshape(conj(ANA_3D), lnh * n_freqs, step);
    CwJ_mat = reshape(Conv_wJ3D,    lnh * n_freqs, step);
    CJ_mat  = reshape(Conv_J3D,     lnh * n_freqs, step);

    total      = reshape(sum((CwJ_mat * Jint) .* A_conj, 2), lnh, n_freqs);
    totalgamma = -Mat.gamma * reshape(sum((CJ_mat * Jint) .* A_conj, 2), lnh, n_freqs);

    Exchange.WJ   = 0.5 * imag(total)      ./ Excitation.S0;
    Exchange.Pabs = 0.5 * real(totalgamma) ./ Excitation.S0;

    % --- 2. WP from g(t) = (1 + Mr*cos(t)) / (1 + Mp*cos(t)) ---
    Pint = Excitation.P_mat;
    if ~any(Pint(:))
        Exchange.WP = zeros(lnh, n_freqs);
    else
        mod_func_p = (1 + Mr * cos(t)) ./ (1 + Params.Mp * cos(t));
        flistdy_p  = fftshift(fft(mod_func_p)) / length(t);
        f_coeffs_p = flistdy_p(mid - 2*nF : mid + 2*nF).';
        Exchange.fcoeffs = repmat(f_coeffs_p, 1, n_freqs);

        T_p      = toeplitz(f_coeffs_p(2*nF + 1 : -1 : 1), f_coeffs_p(2*nF + 1 : 4*nF + 1));
        Conv_P3D = reshape(T_p * A_2D, lnh, n_freqs, step);
        Exchange.conv = Conv_P3D;

        CP_mat  = reshape(Conv_P3D, lnh * n_freqs, step);
        total_p = fre .* reshape(sum((CP_mat * Pint) .* A_conj, 2), lnh, n_freqs);
        Exchange.WP = 0.5 * imag(total_p) ./ Excitation.S0;
    end
end
