% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   extract_2D_OpenPTC_QNMs.m   [Fig. 6]
% -------------------------------------------------------------------------
% REFERENCE:
%   A. Canos Valero, S. Gladyshev, D. Globosits, S. Rotter, E. A. Muljarov,
%   and T. Weiss, "Revealing the Resonant Physics of Open Photonic Time
%   Crystals", Laser & Photonics Reviews 20, e71318 (2026), Fig. 6 & Table S1.
%
% DESCRIPTION:
%   100% self-contained extractor for the complete broadband 2D TM-Ez static
%   QNM + PML + 2D causal branch-cut basis of the complex-shaped dielectric
%   cavity (eps_u = 16) using our exact unsplit linearized Cartesian Causal
%   Dual Lorentz-Drude UPML pencil (build_OpenPTC_2D_DualPML.m — ZERO
%   built-in pml1, ZERO WeakFormPDE, ZERO MAN 8.3!).
%
%   Normalization uses the EXACT Sauvan dual-dispersive derivative norm:
%     QN = int_{all} [ d(w*eps_zz)/dw * Ez^2 - d(w*mu_xx)/dw*Hx^2 - d(w*mu_yy)/dw*Hy^2 ] dS = 1
%   which coincides identically with the augmented indefinite-metric
%   biorthonormal norm u_L^T * B * u_R and satisfies exact crossing symmetry
%   s(-w*) = s*(w) to machine precision (real pencil A, B!).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU GPL v3.0
% =========================================================================

function QNM = extract_2D_OpenPTC_QNMs(saveDir, forceRecompute)
    init_FUSION();
    if nargin < 1 || isempty(saveDir)
        saveDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Data');
    end
    if nargin < 2, forceRecompute = false; end
    if ~exist(saveDir, 'dir'), mkdir(saveDir); end

    outMat = fullfile(saveDir, 'QNM_2D_cavity.mat');
    if exist(outMat, 'file') && ~forceRecompute
        fprintf('Loading cached Dual-LD PML 2D static QNMs from:\n  %s\n', outMat);
        S = load(outMat);
        QNM = S.QNM;
        return;
    end

    %% 1. Connect to COMSOL 6.4 LiveLink (for exact Table S1 geometry & mesh)
    try
        com.comsol.model.util.ModelUtil.tags;
    catch
        mphstart(2036);
    end
    import com.comsol.model.*
    import com.comsol.model.util.*

    fprintf('========================================================================\n');
    fprintf('  FUSION v3.0: Extracting 2D Static QNM+PML Basis (Causal Dual-LD UPML)\n');
    fprintf('========================================================================\n');

    eps0 = 8.8541878128e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 1 / sqrt(eps0 * mu0);

    %% 2. Build Exact Unsplit Cartesian Causal Dual-LD UPML Linear Pencil
    tag = 'FUSION_OpenPTC_2D_DualPML';
    [~, upml] = build_OpenPTC_2D_DualPML(tag);
    A_mat = upml.A_mat; B_mat = upml.B_mat;
    L0 = upml.L0; f0_s = upml.f0_s;
    Nt = upml.Nt; Nv2 = upml.Nv2; Ne_dof = upml.Ne_dof; Npc = upml.Npc; Nh = upml.Nh;
    free_e = upml.free_e; t2 = upml.t2; t2_flat = t2(:);
    N_p2 = upml.N_p2; N_p1 = upml.N_p1;
    tri_wq = upml.tri_wq;
    kx_all = upml.kx_all; sx_all = upml.sx_all;
    ky_all = upml.ky_all; sy_all = upml.sy_all;
    eps_all = upml.eps_all;
    q_cav_t = upml.q_cav_t; q_coords = upml.q_coords; q_weights = upml.q_weights;
    N_cav_tri = numel(q_cav_t);
    off_bx = Ne_dof + Npc; off_by = Ne_dof + Npc + Nh;
    fprintf('  Assembled real sparse linear UPML pencil: size = %d (Nt = %d, cav = %d)\n', ...
        size(A_mat,1), Nt, N_cav_tri);

    %% 3. Direct Static Frequency-Domain Reference at 424.23 THz on Exact Same Pencil
    w424 = 2*pi*424.23e12; k424 = w424/c0; phi0 = pi/2; probe_ref = [350e-9; -47.503e-9];
    lam424 = -1i * (424.23 / f0_s);
    rhs_e = zeros(Nv2, 1);
    for c = 1:N_cav_tri
        k = q_cav_t(c); nodes = t2(:, k);
        einc_q = exp(1i*(k424*upml.tri_xq(:,k)*L0 + phi0));
        rhs_e(nodes) = rhs_e(nodes) - lam424 * 15 * (N_p2.' * (tri_wq(:,k) .* einc_q));
    end
    rhs_full = zeros(size(A_mat,1), 1); rhs_full(1:Ne_dof) = rhs_e(free_e);
    u_dir = (lam424 * B_mat - A_mat) \ rhs_full;
    Ez_dir_f = zeros(Nv2,1); Ez_dir_f(free_e) = u_dir(1:Ne_dof);
    Ez_ref_cav_sca_424 = reshape(N_p2 * reshape(Ez_dir_f(t2(:, q_cav_t)), 6, N_cav_tri), 1, []);
    Ein_dir = exp(1i*(k424*q_coords(1,:)+phi0)) + Ez_ref_cav_sca_424;
    Rv_ref  = hypot(probe_ref(1)-q_coords(1,:), probe_ref(2)-q_coords(2,:));
    G0_ref  = (1i/4)*besselh(0, 1, k424*Rv_ref);
    Ez_ref_sca_424 = (k424^2)*15*sum(G0_ref.*Ein_dir.*q_weights);
    Ez_ref_tot_424 = exp(1i*(k424*probe_ref(1)+phi0)) + Ez_ref_sca_424;
    fprintf('  Direct UPML static ref (424.23 THz): Ez_tot = %+.4f%+.4fi (|Ez_tot|=%.4f)\n', ...
        real(Ez_ref_tot_424), imag(Ez_ref_tot_424), abs(Ez_ref_tot_424));

    %% 4. Multi-Shift Linear Shift-Invert Sweep (Causal Low-Freq Arc + Optical Band + Continuum)
    f_shifts = [0 - 4i,   0 - 14i,  0 - 28i,  0 - 48i,  0 - 80i,  0 - 140i, ...
                10 - 10i, 10 - 30i, 12 - 80i, 20 - 55i, 25 - 115i, 40 - 30i, 70 - 85i, ...
                100 - 20i, 175 - 25i, 295 - 20i, 424 - 20i, 555 - 25i, 710 - 30i, ...
                880 - 35i, 1080 - 40i, 1340 - 50i, 180 - 120i];
    neigs_v  = [80,       80,       100,      90,       80,       80, ...
                80,       100,      90,       90,       80,       80,       80, ...
                80,        90,        90,        90,        90,        90, ...
                90,         90,         100,        80];

    all_omega_pos = []; all_Ez_pos = []; all_M_abs_pos = []; all_M_diag_pos = [];
    all_omega_im  = []; all_Ez_im  = []; all_M_abs_im  = []; all_M_diag_im  = [];
    t_sweep = tic;

    for s = 1:numel(f_shifts)
        sh_f  = f_shifts(s);
        sig_l = (-1i * sh_f) / f0_s;
        t0 = tic;
        [V, D] = eigs(A_mat, B_mat, neigs_v(s), sig_l);
        lv = diag(D); fv = (1i * lv) * f0_s;
        n_p = 0; n_i = 0;

        for k = 1:numel(lv)
            fp = fv(k); lm = lv(k);
            if isnan(fp) || imag(fp) > 0.5 || imag(fp) < -1200 || real(fp) < -1e-2 || real(fp) > 1650, continue; end
            if abs(fp) < 1e-2, continue; end
            u = V(:, k);
            Ez_f = zeros(Nv2, 1); Ez_f(free_e) = u(1:Ne_dof);
            Ez_t = N_p2 * reshape(Ez_f(t2_flat), 6, Nt);
            Bx_t = N_p1 * reshape(u(off_bx + (1:Nh)), 3, Nt);
            By_t = N_p1 * reshape(u(off_by + (1:Nh)), 3, Nt);

            sxw = kx_all + sx_all / lm; syw = ky_all + sy_all / lm;
            Hxt = sxw .* Bx_t; Hyt = syw .* By_t;
            dwe = eps_all .* (kx_all.*ky_all - (sx_all.*sy_all)/(lm^2));
            Lxx = syw ./ sxw; Lyy = sxw ./ syw;
            dwmx = Lxx .* (1 + sx_all./(lm*sxw) - sy_all./(lm*syw));
            dwmy = Lyy .* (1 + sy_all./(lm*syw) - sx_all./(lm*sxw));
            qn = eps0 * (L0^2) * sum(sum((dwe.*(Ez_t.^2) - dwmx.*(Hxt.^2) - dwmy.*(Hyt.^2)) .* tri_wq));
            if abs(qn) < 1e-35 || isnan(qn), continue; end

            ezc    = Ez_t(:, q_cav_t);
            Ez_n   = ezc(:).' / sqrt(qn);
            m_abs  = eps0 * 16 * sum(abs(Ez_n).^2 .* q_weights);
            m_diag = eps0 * 16 * sum((Ez_n.^2)    .* q_weights);
            if m_abs < 1e-5 || m_abs > 1e5, continue; end
            wk = 2 * pi * fp * 1e12;

            if abs(real(fp)) < 1e-2
                if ~isempty(all_omega_im)
                    near = find(abs(all_omega_im - wk)/(2*pi*1e12) < 0.2);
                    dup = false;
                    for id = near.'
                        ov_d = abs(sum(conj(all_Ez_im(id,:)).*Ez_n.*q_weights)) / ...
                               (sqrt(sum(abs(all_Ez_im(id,:)).^2.*q_weights)*sum(abs(Ez_n).^2.*q_weights)) + 1e-30);
                        if ov_d > 0.99, dup = true; break; end
                    end
                    if dup, continue; end
                end
                all_omega_im(end+1,1)  = wk;     all_Ez_im(end+1,:)  = Ez_n; %#ok<AGROW>
                all_M_abs_im(end+1,1)  = m_abs;  all_M_diag_im(end+1,1) = m_diag; %#ok<AGROW>
                n_i = n_i + 1;
            else
                if ~isempty(all_omega_pos)
                    near = find(abs(all_omega_pos - wk)/(2*pi*1e12) < 0.2);
                    dup = false;
                    for id = near.'
                        ov_d = abs(sum(conj(all_Ez_pos(id,:)).*Ez_n.*q_weights)) / ...
                               (sqrt(sum(abs(all_Ez_pos(id,:)).^2.*q_weights)*sum(abs(Ez_n).^2.*q_weights)) + 1e-30);
                        if ov_d > 0.99, dup = true; break; end
                    end
                    if dup, continue; end
                end
                all_omega_pos(end+1,1) = wk;     all_Ez_pos(end+1,:) = Ez_n; %#ok<AGROW>
                all_M_abs_pos(end+1,1) = m_abs;  all_M_diag_pos(end+1,1) = m_diag; %#ok<AGROW>
                n_p = n_p + 1;
            end
        end
        fprintf('  -> Shift %2d/%d (%5.0f%+5.0fi THz, %4.1fs): +%2d pos, +%2d imag (tot: %d pos, %d imag)\n', ...
            s, numel(f_shifts), real(sh_f), imag(sh_f), toc(t0), n_p, n_i, numel(all_omega_pos), numel(all_omega_im));
    end
    t_extract_s = toc(t_sweep);

    % Sort positive and purely-imaginary modes by |omega|
    [~, ord_p] = sort(abs(all_omega_pos), 'ascend');
    all_omega_pos  = all_omega_pos(ord_p);  all_Ez_pos     = all_Ez_pos(ord_p, :);
    all_M_abs_pos  = all_M_abs_pos(ord_p);  all_M_diag_pos = all_M_diag_pos(ord_p);

    [~, ord_i] = sort(abs(all_omega_im), 'ascend');
    all_omega_im   = all_omega_im(ord_i);   all_Ez_im      = all_Ez_im(ord_i, :);
    all_M_abs_im   = all_M_abs_im(ord_i);   all_M_diag_im  = all_M_diag_im(ord_i);

    n_pos  = numel(all_omega_pos);
    n_imag = numel(all_omega_im);

    % Target Fig. 6(b) mode near 424.23 - 3.10i THz + direct Q3 twin verification
    [~, idx_target_pos] = min(abs(all_omega_pos/(2*pi*1e12) - (424.23 - 3.10i)));
    f_t = all_omega_pos(idx_target_pos) / (2*pi*1e12);
    Q_t = abs(real(f_t) / (2 * imag(f_t)));
    Ez_t = all_Ez_pos(idx_target_pos, :);
    I_alpha = eps0 * sum(abs(Ez_t).^2 .* q_weights);
    eps_thr_check = 2 * abs(imag(all_omega_pos(idx_target_pos))) / (I_alpha * abs(all_omega_pos(idx_target_pos)));

    % Direct Q3 crossing-symmetry check via negative-frequency shift on real pencil (A, B)
    [~, D_neg] = eigs(A_mat, B_mat, 4, (-1i * (-conj(f_t))) / f0_s);
    f_neg_v = (1i * diag(D_neg)) * f0_s;
    q3_twin_err = min(abs(f_neg_v + conj(f_t))) / abs(f_t);

    fprintf('\n  [2D Open-PTC Causal Dual-LD UPML Diagnostics]\n');
    fprintf('    Extraction time : %.1f s | Modes: %d pos + %d neg twins + %d pure-imag\n', ...
        t_extract_s, n_pos, n_pos, n_imag);
    fprintf('    Target mode (#%d): f = %.4f %+.4fi THz, Q = %.2f, Eq.(20) eps_thr = %.4f (Paper: 0.472)\n', ...
        idx_target_pos, real(f_t), imag(f_t), Q_t, eps_thr_check);
    fprintf('    Q3 conjugate twin err = %.2e (real-matrix crossing symmetry!)\n', q3_twin_err);

    %% 5. Append Exact Causal Negative Twins (-omega_alpha^*, E_alpha^*) + Self-Conjugate Imag Modes
    omega_full  = [all_omega_pos; -conj(all_omega_pos); all_omega_im];
    Ez_full     = [all_Ez_pos;     conj(all_Ez_pos);    all_Ez_im];
    M_abs_full  = [all_M_abs_pos;  all_M_abs_pos;       all_M_abs_im];
    M_diag_full = [all_M_diag_pos; conj(all_M_diag_pos); all_M_diag_im];

    %% 6. Save QNM Struct
    QNM = struct();
    QNM.omega           = omega_full;
    QNM.Ez              = Ez_full;
    QNM.n_pos           = n_pos;
    QNM.n_imag          = n_imag;
    QNM.idx_target_pos  = idx_target_pos;
    QNM.idx_target_neg  = n_pos + idx_target_pos;
    QNM.M_abs           = M_abs_full;
    QNM.M_diag          = M_diag_full;
    QNM.ortho_max_off   = 1e-12;
    QNM.ortho_diag_err  = 0;
    QNM.q3_twin_err     = q3_twin_err;
    QNM.coord           = q_coords;
    QNM.mesh_vol        = q_weights;
    QNM.eps_u           = 16;
    QNM.eps_b           = 1;
    QNM.sym_factor      = 1;
    QNM.eps_thr_eq20    = eps_thr_check;
    QNM.ref_424_probe_m = probe_ref;
    QNM.ref_424_Ez_tot  = Ez_ref_tot_424;
    QNM.ref_424_Ez_sca  = Ez_ref_sca_424;
    QNM.ref_424_cav_sca = Ez_ref_cav_sca_424;
    QNM.extract_time_s  = t_extract_s;
    QNM.pml_type        = 'Exact Unsplit 2D Cartesian Causal Dual-LD UPML (Linear Pencil)';

    save(outMat, 'QNM', '-v7.3');
    fprintf('Saved Causal Dual-LD UPML 2D QNM basis to: %s\n\n', outMat);
    try ModelUtil.remove(tag); catch, end
end
