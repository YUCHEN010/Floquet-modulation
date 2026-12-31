% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   extract_3D_Sphere_Axisym_QNMs.m   [Fig. 7]
% -------------------------------------------------------------------------
% REFERENCE:
%   G. Ptitcyn et al., "Floquet-Mie Theory for Time-Varying Dispersive
%   Spheres", Laser & Photonics Reviews 17, 2100683 (2023), Fig. 5(e).
%
% DESCRIPTION:
%   100% self-contained extractor for the complete 3D static QNM basis
%   (E, H, P, J) of the strongly dispersive Lorentz sphere using our
%   2D Axisymmetric (m = 1) PURE-emw Causal Second-Order Spherical Dual
%   Lorentz-Drude PML model (build_LorentzSphere_3D_DualPML.m — ZERO
%   WeakFormPDE, ZERO built-in pml1, ZERO MAN 8.3!).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU GPL v3.0
% =========================================================================

function [QNM, cfg] = extract_3D_Sphere_Axisym_QNMs(caseName, saveDir, forceRecompute)
    init_FUSION();
    if nargin < 1 || isempty(caseName), caseName = 'Fig5e'; end
    if nargin < 2 || isempty(saveDir)
        saveDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'Data');
    end
    if nargin < 3, forceRecompute = false; end
    if ~exist(saveDir, 'dir'), mkdir(saveDir); end

    outMat = fullfile(saveDir, sprintf('QNM_3D_%s.mat', caseName));
    if exist(outMat, 'file') && ~forceRecompute
        fprintf('Loading cached Dual-LD PML 3D static QNMs for %s from:\n  %s\n', caseName, outMat);
        S = load(outMat); QNM = S.QNM; cfg = S.cfg;
        return;
    end

    %% 1. Connect to COMSOL 6.4 LiveLink
    try
        com.comsol.model.util.ModelUtil.tags;
    catch
        if isempty(which('mphstart'))
            candMli = {'D:\Program Files\COMSOL\COMSOL64\Multiphysics\mli', ...
                       'C:\Program Files\COMSOL\COMSOL64\Multiphysics\mli'};
            for ic = 1:numel(candMli)
                if exist(candMli{ic}, 'dir'), addpath(candMli{ic}); break; end
            end
        end
        mphstart(2036);
    end
    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 299792458.0;

    fprintf('=============================================================================\n');
    fprintf('  FUSION v3.0: Extracting 3D Lorentz Sphere QNMs (Causal Dual-LD PML, m=1)\n');
    fprintf('=============================================================================\n');

    tag = ['FUSION_LorentzSphere_DualPML_' caseName];
    [model, cfg] = build_LorentzSphere_3D_DualPML(caseName, tag);

    %% 2. Multi-Shift Pure-emw arpacknonlinear Sweep
    % Covers lower polariton, surface plasmon (w_SP=1.249), longitudinal plasmon
    % (w_LO=1.456), high-frequency modes, and dual-LD PML continuum modes!
    f_n_THz  = cfg.omega_n / (2 * pi * 1e12);
    shifts_w = [0.65+0.02i, 0.90+0.02i, 0.98+0.005i, 1.13+0.03i, 1.25+0.02i, 1.46+0.02i, 1.15+0.35i, 1.70+0.40i, 0.45+0.35i, 2.40+0.45i];
    neigs_sh = [40,         40,         40,          40,         50,         50,         50,         50,         50,         50];
    scale_w  = [0.30,       0.20,       0.12,        0.22,       0.25,       0.30,       0.40,       0.50,       0.40,       0.70];
    w_min_k  = 0.05 * cfg.omega_n;
    w_max_k  = 4.50 * cfg.omega_n;

    e1   = model.sol('sol1').feature('e1');
    eig1 = model.study('std1').feature('eig');

    all_w  = [];
    all_Er = []; all_Ep = []; all_Ez = [];
    all_Hr = []; all_Hp = []; all_Hz = [];
    all_shift_dist = [];
    r_2d = []; z_2d = []; w_2d_area = [];

    for s = 1:numel(shifts_w)
        sh_THz = shifts_w(s) * f_n_THz;
        sh_str = sprintf('(%.6g+%.6g*j) [THz]', real(sh_THz), imag(sh_THz));
        eig1.set('neigs', neigs_sh(s)); eig1.set('shift', sh_str);
        e1.set('neigs', neigs_sh(s));   e1.set('shift', sh_str);
        e1.set('scalingnep', 2 * pi * (scale_w(s) * f_n_THz) * 1e12);
        fprintf('  -> Shift %d/%d: w/w_n = %.2f%+.2fi (neigs=%d)... ', ...
            s, numel(shifts_w), real(shifts_w(s)), imag(shifts_w(s)), neigs_sh(s));
        t0 = tic;
        try
            model.sol('sol1').runAll;
        catch ME
            fprintf('WARN (%s), skipping.\n', ME.message);
            continue;
        end

        if isempty(r_2d)
            vol_exact_full = (4/3) * pi * (cfg.R^3);
            tmp_mv = mpheval(model, 'meshvol', 'pattern', 'gauss', 'selection', 'sel_sph', 'solnum', 1);
            r_2d      = double(tmp_mv.p(1, :));
            z_2d      = double(tmp_mv.p(2, :));
            w_2d_area = double(tmp_mv.d1(1, :));
            vol_from_2d = sum(2 * pi * r_2d .* w_2d_area);
            if abs(vol_from_2d / vol_exact_full - 1) > 0.05
                if abs(sum(w_2d_area) / vol_exact_full - 1) < 0.05
                    w_2d_area = w_2d_area ./ max(2 * pi * r_2d, 1e-30);
                else
                    w_2d_area = w_2d_area * (vol_exact_full / vol_from_2d);
                end
            end
        end

        [w_raw, QN_raw] = mphglobal(model, {'QNM_omega', 'QN'}, 'solnum', 'all', 'dataset', 'dset1', 'Complexout', 'on');
        eh_2d = mpheval(model, {'emw.Er','emw.Ephi','emw.Ez','emw.Hr','emw.Hphi','emw.Hz'}, ...
            'pattern', 'gauss', 'selection', 'sel_sph', 'solnum', 'all', 'Complexout', 'on');

        w_rev = 2 * pi * r_2d .* w_2d_area;
        w_LO_ref = sqrt(cfg.omega0_L^2 + cfg.omegap_L^2 - (cfg.gamma_L/2)^2) + 1i*(cfg.gamma_L/2);
        is_lo_shift = abs(shifts_w(s)*cfg.omega_n - w_LO_ref) / cfg.omega_n < 0.05;

        n_add = 0;
        for k = 1:numel(w_raw)
            wk  = w_raw(k);
            qnk = QN_raw(k);
            if isnan(wk) || isnan(qnk) || abs(qnk) < 1e-35, continue; end
            if real(wk) < w_min_k || real(wk) > w_max_k || imag(wk) < -1e-3*cfg.omega_n || imag(wk) > 2.5*cfg.omega_n
                continue;
            end
            % Keep only modes strictly inside the converged arpacknonlinear Taylor trust disk!
            shift_dist = abs(wk - shifts_w(s)*cfg.omega_n) / (scale_w(s) * cfg.omega_n);
            if shift_dist > 0.90
                continue;
            end
            is_lo_mode = abs(wk - w_LO_ref) / cfg.omega_n < 0.03;
            if ~is_lo_shift && is_lo_mode, continue; end

            Erk = eh_2d.d1(k,:) / sqrt(qnk); Epk = eh_2d.d2(k,:) / sqrt(qnk); Ezk = eh_2d.d3(k,:) / sqrt(qnk);
            Hrk = eh_2d.d4(k,:) / sqrt(qnk); Hpk = eh_2d.d5(k,:) / sqrt(qnk); Hzk = eh_2d.d6(k,:) / sqrt(qnk);
            if any(isnan(Erk)), continue; end

            E_ener = eps0 * sum((abs(Erk).^2 + abs(Epk).^2 + abs(Ezk).^2) .* w_rev);
            if E_ener < 1e-6 || E_ener > 1e6, continue; end

            % Spatial-overlap deduplication across shifts (handles Taylor-edge frequency drift up to 0.03*w_n;
            % always keeps the copy closest to its own arpacknonlinear shift center!)
            is_dup = false;
            if ~isempty(all_w) && ~is_lo_mode
                near = find(abs(all_w - wk) / cfg.omega_n < 0.03);
                n2 = sqrt(sum((abs(Erk).^2 + abs(Epk).^2 + abs(Ezk).^2) .* w_rev));
                for id = near.'
                    ip = sum((conj(all_Er(id,:)).*Erk + conj(all_Ep(id,:)).*Epk + conj(all_Ez(id,:)).*Ezk) .* w_rev);
                    n1 = sqrt(sum((abs(all_Er(id,:)).^2 + abs(all_Ep(id,:)).^2 + abs(all_Ez(id,:)).^2) .* w_rev));
                    if abs(ip) / (n1*n2 + 1e-30) > 0.96
                        if shift_dist < all_shift_dist(id)
                            all_w(id) = wk;
                            all_Er(id,:) = Erk; all_Ep(id,:) = Epk; all_Ez(id,:) = Ezk;
                            all_Hr(id,:) = Hrk; all_Hp(id,:) = Hpk; all_Hz(id,:) = Hzk;
                            all_shift_dist(id) = shift_dist;
                        end
                        is_dup = true;
                        break;
                    end
                end
            end
            if is_dup, continue; end

            all_w(end+1, 1)  = wk;  %#ok<AGROW>
            all_Er(end+1, :) = Erk; all_Ep(end+1, :) = Epk; all_Ez(end+1, :) = Ezk; %#ok<AGROW>
            all_Hr(end+1, :) = Hrk; all_Hp(end+1, :) = Hpk; all_Hz(end+1, :) = Hzk; %#ok<AGROW>
            all_shift_dist(end+1, 1) = shift_dist; %#ok<AGROW>
            n_add = n_add + 1;
        end
        fprintf('added %d modes (%.1f s, tot pos = %d)\n', n_add, toc(t0), numel(all_w));

        % Save solved COMSOL .mph after Shift 3 (on-resonance w/w_n ~ 0.98, with |E| plot & QNM table)
        if s == 3
            save_comsol_model(model, tag, ...
                struct('save_mph', true, 'mode', 'emw_2d_axisym', 'mph_path', cfg.mph_path));
        end
    end

    %% 3. Exact Complex-Symmetric Biorthonormalization of Degenerate w_LO Cluster
    w_rev    = 2 * pi * r_2d .* w_2d_area;
    w_LO_ref = sqrt(cfg.omega0_L^2 + cfg.omegap_L^2 - (cfg.gamma_L/2)^2) + 1i*(cfg.gamma_L/2);
    idx_lo   = find(abs(all_w - w_LO_ref) / cfg.omega_n < 0.03);
    if numel(idx_lo) > 1
        chi_lo = (-cfg.eps_inf * cfg.omegap_L^2) ./ (all_w(idx_lo).^2 - cfg.omega0_L^2 - 1i * all_w(idx_lo) * cfg.gamma_L);
        D1_c = eps0 * cfg.eps_inf; D2_c = -mu0;
        D3_c = cfg.omega0_L^2 / (eps0 * cfg.eps_inf * cfg.omegap_L^2);
        D4_c = -1 / (eps0 * cfg.eps_inf * cfg.omegap_L^2);
        ErL = all_Er(idx_lo,:); EpL = all_Ep(idx_lo,:); EzL = all_Ez(idx_lo,:);
        HrL = all_Hr(idx_lo,:); HpL = all_Hp(idx_lo,:); HzL = all_Hz(idx_lo,:);
        Emat = (ErL.*w_rev)*ErL.' - (EpL.*w_rev)*EpL.' + (EzL.*w_rev)*EzL.';
        Hmat = (HrL.*w_rev)*HrL.' - (HpL.*w_rev)*HpL.' + (HzL.*w_rev)*HzL.';
        chL  = eps0 * chi_lo; wL = all_w(idx_lo);
        G_lo = (D1_c + (chL*chL.').*(D3_c - (wL*wL.')*D4_c)) .* Emat + (-D2_c) * Hmat;
        true_lo = find(abs(diag(G_lo) - 1) < 0.15 & abs(wL - w_LO_ref)/cfg.omega_n < 0.01);
        if numel(true_lo) > 1
            G_sub = 0.5 * (G_lo(true_lo, true_lo) + G_lo(true_lo, true_lo).');
            [U_g, D_g] = eig(G_sub); d_g = diag(D_g);
            U_g = U_g ./ sqrt(sum(U_g.^2, 1));
            keep_g = find(abs(d_g) > 5e-2);
            T_orth = diag(1 ./ sqrt(d_g(keep_g))) * U_g(:, keep_g).';
            non_lo = setdiff(1:numel(all_w), idx_lo(true_lo));
            all_w  = [all_w(non_lo);  repmat(w_LO_ref, numel(keep_g), 1)];
            all_Er = [all_Er(non_lo,:); T_orth * ErL(true_lo,:)];
            all_Ep = [all_Ep(non_lo,:); T_orth * EpL(true_lo,:)];
            all_Ez = [all_Ez(non_lo,:); T_orth * EzL(true_lo,:)];
            all_Hr = [all_Hr(non_lo,:); T_orth * HrL(true_lo,:)];
            all_Hp = [all_Hp(non_lo,:); T_orth * HpL(true_lo,:)];
            all_Hz = [all_Hz(non_lo,:); T_orth * HzL(true_lo,:)];
            fprintf('  [w_LO Biorthonormalization] %d -> %d independent LO modes\n', numel(true_lo), numel(keep_g));
        end
    end

    [~, ord] = sort(real(all_w), 'ascend');
    all_w  = all_w(ord);
    all_Er = all_Er(ord,:); all_Ep = all_Ep(ord,:); all_Ez = all_Ez(ord,:);
    all_Hr = all_Hr(ord,:); all_Hp = all_Hp(ord,:); all_Hz = all_Hz(ord,:);
    n_pos  = numel(all_w);
    fprintf('\nCollected %d positive-frequency m=1 Dual-LD PML 3D QNMs (total with twins: %d).\n', n_pos, 2*n_pos);

    %% 4. Unfold 2D (r, z) -> 3D Quarter-Sphere (sym_factor = 4, 8-pt Gauss-Legendre in phi)
    gl_u = [-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, ...
            +0.1834346424956498, +0.5255324099163290, +0.7966664774136267, +0.9602898564975363];
    gl_w = [ 0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620, ...
             0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763];
    phi_q = (pi / 4) * (gl_u + 1);
    w_phi = (pi / 4) * gl_w;

    n_2d = numel(r_2d); n_phi = numel(phi_q); n_3d = n_2d * n_phi;
    x_3d = zeros(1, n_3d); y_3d = zeros(1, n_3d); z_3d = zeros(1, n_3d); w_vol = zeros(1, n_3d);
    Ex_pos = zeros(n_pos, n_3d); Ey_pos = zeros(n_pos, n_3d); Ez_pos = zeros(n_pos, n_3d);
    Hx_pos = zeros(n_pos, n_3d); Hy_pos = zeros(n_pos, n_3d); Hz_pos = zeros(n_pos, n_3d);

    sq2 = sqrt(2);
    for ip = 1:n_phi
        idx = (ip - 1)*n_2d + (1:n_2d);
        cp = cos(phi_q(ip)); sp = sin(phi_q(ip));
        x_3d(idx)  = r_2d * cp; y_3d(idx) = r_2d * sp; z_3d(idx) = z_2d;
        w_vol(idx) = r_2d .* w_2d_area * w_phi(ip);
        Ex_pos(:, idx) = sq2 * (all_Er * (cp^2) + 1i * all_Ep * (sp^2));
        Ey_pos(:, idx) = sq2 * (all_Er - 1i * all_Ep) * (sp * cp);
        Ez_pos(:, idx) = sq2 * (all_Ez * cp);
        Hx_pos(:, idx) = sq2 * (-1i * all_Hr - all_Hp) * (sp * cp);
        Hy_pos(:, idx) = sq2 * (-1i * all_Hr * (sp^2) + all_Hp * (cp^2));
        Hz_pos(:, idx) = sq2 * (-1i * all_Hz * sp);
    end

    chi_pos = (-cfg.eps_inf * cfg.omegap_L^2) ./ (all_w.^2 - cfg.omega0_L^2 - 1i * all_w * cfg.gamma_L);
    Px_pos = (eps0 * chi_pos) .* Ex_pos; Py_pos = (eps0 * chi_pos) .* Ey_pos; Pz_pos = (eps0 * chi_pos) .* Ez_pos;
    Jx_pos = (1i * all_w) .* Px_pos;     Jy_pos = (1i * all_w) .* Py_pos;     Jz_pos = (1i * all_w) .* Pz_pos;

    QNM = struct();
    QNM.caseName   = caseName;
    QNM.n_pos      = n_pos;
    QNM.sym_factor = 4;
    QNM.coord      = [x_3d; y_3d; z_3d];
    QNM.mesh_vol   = w_vol;
    QNM.omega      = [all_w;  -conj(all_w)];
    QNM.Ex = [Ex_pos; conj(Ex_pos)]; QNM.Ey = [Ey_pos; conj(Ey_pos)]; QNM.Ez = [Ez_pos; conj(Ez_pos)];
    QNM.Hx = [Hx_pos; conj(Hx_pos)]; QNM.Hy = [Hy_pos; conj(Hy_pos)]; QNM.Hz = [Hz_pos; conj(Hz_pos)];
    QNM.Px = [Px_pos; conj(Px_pos)]; QNM.Py = [Py_pos; conj(Py_pos)]; QNM.Pz = [Pz_pos; conj(Pz_pos)];
    QNM.Jx = [Jx_pos; conj(Jx_pos)]; QNM.Jy = [Jy_pos; conj(Jy_pos)]; QNM.Jz = [Jz_pos; conj(Jz_pos)];
    QNM.D_1 = (eps0 * cfg.eps_inf) * ones(1, n_3d);
    QNM.D_2 = (-mu0) * ones(1, n_3d);
    QNM.D_3 = (cfg.omega0_L^2 / (eps0 * cfg.eps_inf * cfg.omegap_L^2)) * ones(1, n_3d);
    QNM.D_4 = (-1 / (eps0 * cfg.eps_inf * cfg.omegap_L^2)) * ones(1, n_3d);

    eps_fun = @(w) cfg.eps_inf * (1 - (cfg.omegap_L^2) ./ (w.^2 - cfg.omega0_L^2 - 1i * w * cfg.gamma_L));
    QNM.eps = eps_fun(QNM.omega);
    QNM.pml_type = 'Causal 2nd-Order Spherical Dual-LD PML (Pure-emw m=1)';

    %% 5. Immediate Static Broadband Verification vs Exact Analytical Mie via 3D Free-Space Green
    w_test = linspace(0.65, 1.35, 36).' * cfg.omega_n;
    k_test = w_test / c0;
    [Ex_mie, Hy_mie] = analytical_static_Mie_3D(w_test, cfg.R, eps_fun, cfg.r_A(3), cfg.r_B(1), 14);
    Einc_x = exp(-1i * (QNM.coord(3,:).' * k_test.'));
    E_int0 = 4 * ((QNM.Ex .* w_vol) * Einc_x);
    a_stat = (-eps0 * (QNM.omega .* (QNM.eps - 1)) .* E_int0) ./ (w_test.' - QNM.omega);
    [Ex_qnm_P, Hy_qnm_P] = green3D_external_EH(QNM.coord, w_vol, QNM.Px.'*a_stat, QNM.Py.'*a_stat, QNM.Pz.'*a_stat, k_test, cfg.r_A(3), cfg.r_B(1));

    err_Ex_P = norm(Ex_qnm_P - Ex_mie) / norm(Ex_mie);
    err_Hy_P = norm(Hy_qnm_P - Hy_mie) / norm(Hy_mie);

    fprintf('\n--- Static Broadband Verification vs Exact Analytical Mie (%s, Dual-LD PML) ---\n', caseName);
    fprintf('  3D QNM (Pure-emw Dual-LD PML) + 3D Green: Ex(r_A) L2 err = %5.2f%% | Hy(r_B) L2 err = %5.2f%%\n\n', ...
        100*err_Ex_P, 100*err_Hy_P);

    QNM.static_check = struct('w_test', w_test, 'Ex_mie', Ex_mie, 'Hy_mie', Hy_mie, ...
        'Ex_qnm_P', Ex_qnm_P, 'Hy_qnm_P', Hy_qnm_P, 'err_Ex_P', err_Ex_P, 'err_Hy_P', err_Hy_P);

    save(outMat, 'QNM', 'cfg', '-v7.3');
    fprintf('Saved Dual-LD PML 3D QNM basis to: %s\n\n', outMat);
    ModelUtil.remove(tag);
end
