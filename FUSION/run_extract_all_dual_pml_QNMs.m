% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   run_extract_all_dual_pml_QNMs.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained QNM extraction pipeline for ALL 7 electromagnetic
%   resonators in PRE EX12592 using Causal Second-Order Dual Lorentz-Drude
%   PMLs (pure-emw / pure-ewfd, native COMSOL 6.4 arpacknonlinear, ZERO
%   WeakFormPDE, ZERO built-in pml1, ZERO MAN 8.3!).
%
%   Usage:
%     run_extract_all_dual_pml_QNMs()                  % All 7 models
%     run_extract_all_dual_pml_QNMs({'SphereF'})       % Single/subset
%
%   Supported targets:
%     'SphereF'         -> Cached_Data/Cache_SphereF.mat         (Figs. 2, 3, 8)
%     'NanorodF'        -> Cached_Data/Cache_NanorodF.mat        (Figs. 4a, 9)
%     'BowtieF'         -> Cached_Data/Cache_BowtieF.mat         (Figs. 4b, 10)
%     'DolmenF'         -> Cached_Data/Cache_DolmenF.mat         (Figs. 4c, 11)
%     'CubesubstrateF'  -> Cached_Data/Cache_CubesubstrateF.mat  (Figs. 5, 12)
%     'OpenPTC_2D'      -> Examples/.../Data/QNM_2D_cavity.mat   (Fig. 6)
%     'LorentzSphere_3D'-> Examples/.../Data/QNM_3D_Fig5e.mat    (Fig. 7)
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function summary = run_extract_all_dual_pml_QNMs(targets)
    fusionRoot = init_FUSION();
    cacheDir   = fullfile(fusionRoot, 'Cached_Data');
    refDir     = fullfile(fusionRoot, 'Reference_Data');
    if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end

    if nargin < 1 || isempty(targets)
        targets = {'SphereF', 'NanorodF', 'BowtieF', 'DolmenF', 'CubesubstrateF', ...
                   'OpenPTC_2D', 'LorentzSphere_3D'};
    elseif ischar(targets) || isstring(targets)
        targets = {char(targets)};
    end

    % Connect to COMSOL 6.4 LiveLink Server (port 2036)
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

    summary = struct();
    for it = 1:numel(targets)
        name = targets{it};
        fprintf('\n=====================================================================\n');
        fprintf('  FUSION v3.0 (Causal Dual-LD PML) — Extracting: %s\n', name);
        fprintf('=====================================================================\n');
        t_all = tic;
        switch name
            case 'SphereF'
                summary.SphereF = extract_SphereF_DualPML(cacheDir);
            case 'NanorodF'
                summary.NanorodF = extract_3D_plasmonic_DualPML('NanorodF', cacheDir, refDir);
            case 'BowtieF'
                summary.BowtieF = extract_3D_plasmonic_DualPML('BowtieF', cacheDir, refDir);
            case 'DolmenF'
                summary.DolmenF = extract_3D_plasmonic_DualPML('DolmenF', cacheDir, refDir);
            case 'CubesubstrateF'
                summary.CubesubstrateF = extract_3D_plasmonic_DualPML('CubesubstrateF', cacheDir, refDir);
            case 'OpenPTC_2D'
                exDir = fullfile(fusionRoot, 'Examples', 'Benchmark_with_CanosValero_LPR2026_20_e71318_Fig6');
                addpath(fullfile(exDir, 'Scripts'));
                Q2D = extract_2D_OpenPTC_QNMs(fullfile(exDir, 'Data'), true);
                summary.OpenPTC_2D = struct('n_pos', Q2D.n_pos, 'eps_thr', Q2D.eps_thr_eq20, ...
                    'ortho_off', Q2D.ortho_max_off, 'time_s', toc(t_all));
            case 'LorentzSphere_3D'
                exDir = fullfile(fusionRoot, 'Examples', 'Benchmark_with_Ptitcyn_LPR2023_17_2100683_Fig5e');
                addpath(fullfile(exDir, 'Scripts'));
                [Q3D, ~] = extract_3D_Sphere_Axisym_QNMs('Fig5e', fullfile(exDir, 'Data'), true);
                summary.LorentzSphere_3D = struct('n_pos', Q3D.n_pos, ...
                    'err_Ex', Q3D.static_check.err_Ex_P, 'err_Hy', Q3D.static_check.err_Hy_P, ...
                    'time_s', toc(t_all));
            otherwise
                error('Unknown target: %s', name);
        end
        fprintf('  [%s] Finished in %.2f s.\n', name, toc(t_all));
    end
end

%% ========================================================================
%  1. SphereF (2D Axisymmetric m = 1 Spherical Dual-LD PML + Q3 Twin Proof)
% =========================================================================
function info = extract_SphereF_DualPML(cacheDir)
    import com.comsol.model.util.*
    eps0 = 8.8541878128e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 299792458.0;

    t0 = tic;
    [model, cfg] = build_SphereF_DualPML('FUSION_SphereF_DualPML');
    nfactor = cfg.Mat.nfactor;
    fn_THz  = cfg.fn_THz;

    % Multi-shift extraction capturing ED, EQ, and radiative PML modes
    % Shift 1 (0.43*wp, neigs=16) captures ED + EQ reliably in ~9 s;
    % Shifts 2-3 (0.35*wp, 0.72*wp) capture optional radiative PML modes without
    % hitting the slow deep-continuum ARPACK stall at 0.25*wp.
    shifts_frac = [0.43, 0.35, 0.72];
    neigs_list  = [16,   10,   12];

    all_w  = [];
    all_Er = []; all_Ep = []; all_Ez = [];
    all_Hr = []; all_Hp = []; all_Hz = [];
    r_2d = []; z_2d = []; w_2d_area = [];
    e1 = model.sol('sol1').feature('e1');
    eig1 = model.study('std1').feature('eig');

    bal_err_ED = NaN;
    ED_sol_info = struct('w_norm', NaN, 'bal_rel', NaN, 'eta_PML', NaN);
    EQ_sol_info = struct('w_norm', NaN, 'bal_rel', NaN, 'eta_PML', NaN);
    Eabs_ED_map = []; Eabs_EQ_map = [];
    span_nm = linspace(-60, 60, 200);
    [X_nm, Z_nm] = meshgrid(span_nm, span_nm);
    rz_map = [abs(reshape(X_nm, 1, [])) * 1e-9; reshape(Z_nm, 1, []) * 1e-9];

    for s = 1:numel(shifts_frac)
        sh_THz = shifts_frac(s) * fn_THz;
        sh_str = sprintf('%.8g [THz]', sh_THz);
        eig1.set('neigs', neigs_list(s)); eig1.set('shift', sh_str);
        e1.set('neigs', neigs_list(s));   e1.set('shift', sh_str);
        fprintf('  -> SphereF Shift %d/%d: %.3f*wp (%.1f THz, neigs=%d)... ', ...
            s, numel(shifts_frac), shifts_frac(s), sh_THz, neigs_list(s));
        ts = tic;
        try
            model.sol('sol1').runAll;
        catch ME
            if s == 1
                rethrow(ME);
            else
                fprintf('skipped (auxiliary shift warning: %s)\n', ME.message);
                continue;
            end
        end

        if isempty(r_2d)
            mv = mpheval(model, 'meshvol', 'pattern', 'gauss', 'selection', 'sel_sph', 'solnum', 1);
            r_2d = double(mv.p(1,:)); z_2d = double(mv.p(2,:)); w_2d_area = double(mv.d1(1,:));
            vol_exact = (4/3)*pi*cfg.r0^3;
            vol_2d    = sum(2*pi*r_2d .* w_2d_area);
            if abs(vol_2d/vol_exact - 1) > 0.05 && abs(sum(w_2d_area)/vol_exact - 1) < 0.05
                w_2d_area = w_2d_area ./ max(2*pi*r_2d, 1e-30);
            end
        end

        [w_raw, qn_raw, bal_raw, eta_raw] = mphglobal(model, {'QNM_omega','QN','QN_bal','eta_PML'}, ...
            'solnum', 'all', 'dataset', 'dset1', 'Complexout', 'on');
        eh_2d = mpheval(model, {'emw.Er','emw.Ephi','emw.Ez','emw.Hr','emw.Hphi','emw.Hz'}, ...
            'pattern', 'gauss', 'selection', 'sel_sph', 'solnum', 'all', 'Complexout', 'on');

        w_rev = 2 * pi * r_2d .* w_2d_area;
        n_add = 0;
        for k = 1:numel(w_raw)
            wk = w_raw(k); qnk = qn_raw(k);
            if isnan(wk) || isnan(qnk) || abs(qnk) < 1e-35, continue; end
            if real(wk) < 0.05*nfactor || real(wk) > 1.5*nfactor, continue; end
            if imag(wk) < -1e-4*nfactor || imag(wk) > 0.8*nfactor, continue; end
            Erk = eh_2d.d1(k,:) / sqrt(qnk); Epk = eh_2d.d2(k,:) / sqrt(qnk); Ezk = eh_2d.d3(k,:) / sqrt(qnk);
            Hrk = eh_2d.d4(k,:) / sqrt(qnk); Hpk = eh_2d.d5(k,:) / sqrt(qnk); Hzk = eh_2d.d6(k,:) / sqrt(qnk);
            if any(isnan(Erk)), continue; end

            E_en = eps0 * sum((abs(Erk).^2 + abs(Epk).^2 + abs(Ezk).^2) .* w_rev);
            if E_en < 1e-6 || E_en > 1e6, continue; end

            % Deduplicate
            is_dup = false;
            if ~isempty(all_w)
                near = find(abs(all_w - wk) / nfactor < 2e-3);
                for id = near.'
                    ip = sum((conj(all_Er(id,:)).*Erk + conj(all_Ep(id,:)).*Epk + conj(all_Ez(id,:)).*Ezk) .* w_rev);
                    n1 = sqrt(sum((abs(all_Er(id,:)).^2 + abs(all_Ep(id,:)).^2 + abs(all_Ez(id,:)).^2) .* w_rev));
                    n2 = sqrt(sum((abs(Erk).^2 + abs(Epk).^2 + abs(Ezk).^2) .* w_rev));
                    if abs(ip) / (n1*n2 + 1e-30) > 0.98, is_dup = true; break; end
                end
            end
            if is_dup, continue; end

            all_w(end+1, 1)  = wk; %#ok<AGROW>
            all_Er(end+1, :) = Erk; all_Ep(end+1, :) = Epk; all_Ez(end+1, :) = Ezk; %#ok<AGROW>
            all_Hr(end+1, :) = Hrk; all_Hp(end+1, :) = Hpk; all_Hz(end+1, :) = Hzk; %#ok<AGROW>
            n_add = n_add + 1;

            % Capture ED & EQ 2D field maps as soon as they appear in any shift
            if abs(wk/nfactor - (0.41236 + 0.01792i)) < 0.015 && isempty(Eabs_ED_map)
                bal_err_ED = abs(bal_raw(k)) / abs(qnk);
                ED_sol_info = struct('w_norm', wk/nfactor, 'bal_rel', bal_err_ED, 'eta_PML', real(eta_raw(k)));
                [erM, ezM] = mphinterp(model, {'emw.Er','emw.Ez'}, 'coord', rz_map, 'solnum', k, 'dataset', 'dset1', 'Complexout', 'on');
                eabs = sqrt(2) * sqrt(abs(erM).^2 + abs(ezM).^2) / sqrt(abs(qnk));
                eabs(isnan(eabs)) = 0;
                Eabs_ED_map = reshape(eabs, size(X_nm));
            elseif abs(wk/nfactor - (0.46275 + 0.00153i)) < 0.015 && isempty(Eabs_EQ_map)
                EQ_sol_info = struct('w_norm', wk/nfactor, 'bal_rel', abs(bal_raw(k))/abs(qnk), 'eta_PML', real(eta_raw(k)));
                [erM, ezM] = mphinterp(model, {'emw.Er','emw.Ez'}, 'coord', rz_map, 'solnum', k, 'dataset', 'dset1', 'Complexout', 'on');
                eabs = sqrt(2) * sqrt(abs(erM).^2 + abs(ezM).^2) / sqrt(abs(qnk));
                eabs(isnan(eabs)) = 0;
                Eabs_EQ_map = reshape(eabs, size(X_nm));
            end
        end
        fprintf('added %d modes (%.1f s, total pos = %d)\n', n_add, toc(ts), numel(all_w));

        % Save solved COMSOL .mph after Shift 1 (contains ED & EQ modes + |E| plot + QNM table)
        if s == 1
            save_comsol_model(model, 'FUSION_SphereF_DualPML', ...
                struct('save_mph', true, 'mode', 'emw_2d_axisym', 'mph_path', cfg.mph_path));
        end
    end

    % Direct Q3 Negative-Frequency Twin Verification (Causal Crossing Symmetry s(-w*) = s*(w)!)
    [~, iED] = min(abs(all_w/nfactor - (0.412360 + 0.017923i)));
    [~, iEQ] = min(abs(all_w/nfactor - (0.462751 + 0.001535i)));
    w_ED_pos = all_w(iED);
    w_EQ_pos = all_w(iEQ);
    q3_err_ED = NaN; q3_err_EQ = NaN;
    try
        sh_neg_str = sprintf('%.8g [THz]', -0.43 * fn_THz);
        eig1.set('neigs', 6); eig1.set('shift', sh_neg_str);
        e1.set('neigs', 6);   e1.set('shift', sh_neg_str);
        model.sol('sol1').runAll;
        w_neg_raw = mphglobal(model, 'QNM_omega', 'solnum', 'all', 'dataset', 'dset1', 'Complexout', 'on');
        [~, iED_neg] = min(abs(w_neg_raw - (-conj(w_ED_pos))));
        [~, iEQ_neg] = min(abs(w_neg_raw - (-conj(w_EQ_pos))));
        q3_err_ED = abs(w_neg_raw(iED_neg) + conj(w_ED_pos)) / abs(w_ED_pos);
        q3_err_EQ = abs(w_neg_raw(iEQ_neg) + conj(w_EQ_pos)) / abs(w_EQ_pos);
    catch ME
        fprintf('  [Note] Q3 negative-shift diagnostic skipped: %s\n', ME.message);
    end
    fprintf('  [CAUSAL DUAL-LD PML DIAGNOSTICS — SphereF]\n');
    fprintf('    ED pole: %.6f%+.6fi*wp (Mie exact: 0.412360+0.017923i) | |QN_bal|/|QN| = %.2e | Q3 twin err = %.2e\n', ...
        real(w_ED_pos/nfactor), imag(w_ED_pos/nfactor), ED_sol_info.bal_rel, q3_err_ED);
    fprintf('    EQ pole: %.6f%+.6fi*wp (Mie exact: 0.462751+0.001535i) | |QN_bal|/|QN| = %.2e | Q3 twin err = %.2e\n', ...
        real(w_EQ_pos/nfactor), imag(w_EQ_pos/nfactor), EQ_sol_info.bal_rel, q3_err_EQ);

    % Unfold 2D Axisymmetric m = 1 -> 3D Quarter-Sphere (sym_factor = 4, 8-pt Gauss-Legendre in phi)
    n_pos = numel(all_w);
    gl_u = [-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, ...
            +0.1834346424956498, +0.5255324099163290, +0.7966664774136267, +0.9602898564975363];
    gl_w = [ 0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620, ...
             0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763];
    phi_q = (pi / 4) * (gl_u + 1);
    w_phi = (pi / 4) * gl_w;

    n_2d = numel(r_2d); n_phi = numel(phi_q); n_3d = n_2d * n_phi;
    x_3d = zeros(1, n_3d); y_3d = zeros(1, n_3d); z_3d = zeros(1, n_3d); w_vol = zeros(1, n_3d);
    Ex_p = zeros(n_pos, n_3d); Ey_p = zeros(n_pos, n_3d); Ez_p = zeros(n_pos, n_3d);
    Hx_p = zeros(n_pos, n_3d); Hy_p = zeros(n_pos, n_3d); Hz_p = zeros(n_pos, n_3d);
    sq2 = sqrt(2);
    for ip = 1:n_phi
        idx = (ip-1)*n_2d + (1:n_2d);
        cp = cos(phi_q(ip)); sp = sin(phi_q(ip));
        x_3d(idx) = r_2d * cp; y_3d(idx) = r_2d * sp; z_3d(idx) = z_2d;
        w_vol(idx) = r_2d .* w_2d_area * w_phi(ip);
        Ex_p(:, idx) = sq2 * (all_Er * cp^2 + 1i * all_Ep * sp^2);
        Ey_p(:, idx) = sq2 * (all_Er - 1i * all_Ep) * (sp * cp);
        Ez_p(:, idx) = sq2 * (all_Ez * cp);
        Hx_p(:, idx) = sq2 * (-1i * all_Hr - all_Hp) * (sp * cp);
        Hy_p(:, idx) = sq2 * (-1i * all_Hr * sp^2 + all_Hp * cp^2);
        Hz_p(:, idx) = sq2 * (-1i * all_Hz * sp);
    end

    Mat = cfg.Mat;
    chi_p = (-Mat.eps_inf * Mat.omegap_Ag^2) ./ (all_w.^2 - Mat.omega0_Ag^2 - 1i * all_w * Mat.gamma);
    Px_p = (eps0 * chi_p) .* Ex_p; Py_p = (eps0 * chi_p) .* Ey_p; Pz_p = (eps0 * chi_p) .* Ez_p;
    Jx_p = (1i * all_w) .* Px_p;   Jy_p = (1i * all_w) .* Py_p;   Jz_p = (1i * all_w) .* Pz_p;

    QNM = struct();
    QNM.sym_factor = 4;
    QNM.coord      = [x_3d; y_3d; z_3d];
    QNM.mesh_vol   = w_vol;
    QNM.omega      = [all_w; -conj(all_w)];
    QNM.Ex = [Ex_p; conj(Ex_p)]; QNM.Ey = [Ey_p; conj(Ey_p)]; QNM.Ez = [Ez_p; conj(Ez_p)];
    QNM.Hx = [Hx_p; conj(Hx_p)]; QNM.Hy = [Hy_p; conj(Hy_p)]; QNM.Hz = [Hz_p; conj(Hz_p)];
    QNM.Px = [Px_p; conj(Px_p)]; QNM.Py = [Py_p; conj(Py_p)]; QNM.Pz = [Pz_p; conj(Pz_p)];
    QNM.Jx = [Jx_p; conj(Jx_p)]; QNM.Jy = [Jy_p; conj(Jy_p)]; QNM.Jz = [Jz_p; conj(Jz_p)];
    QNM.D_1 = (eps0 * Mat.eps_inf) * ones(1, n_3d);
    QNM.D_2 = (-mu0) * ones(1, n_3d);
    QNM.D_3 = (Mat.omega0_Ag^2 / (eps0 * Mat.eps_inf * Mat.omegap_Ag^2)) * ones(1, n_3d);
    QNM.D_4 = (-1 / (eps0 * Mat.eps_inf * Mat.omegap_Ag^2)) * ones(1, n_3d);
    QNM.eps = Mat.eps_inf * (1 - Mat.omegap_Ag^2 ./ (QNM.omega.^2 - Mat.omega0_Ag^2 - 1i * QNM.omega * Mat.gamma));

    % Compute coupling score d2_ED (dipole coupling to ED at static limit) for automatic PML ranking
    w_probe = 0.412 * nfactor;
    k_p = w_probe / c0;
    E_inc_p = exp(1i * k_p * QNM.coord(3,:).');
    e_int = 4 * ((QNM.Ex .* w_vol) * E_inc_p);
    d2_ED = abs(QNM.omega .* (QNM.eps - 1) .* e_int ./ (w_probe - QNM.omega));

    XZ_map = struct('X_nm', X_nm, 'Z_nm', Z_nm, 'Eabs_ED', Eabs_ED_map, 'Eabs_EQ', Eabs_EQ_map);
    diagInfo = struct('ED', ED_sol_info, 'EQ', EQ_sol_info, 'q3_err_ED', q3_err_ED, ...
                      'q3_err_EQ', q3_err_EQ, 'time_extract_s', toc(t0), 'pml_type', 'Causal 2nd-Order Spherical Dual-LD PML');

    outFile = fullfile(cacheDir, 'Cache_SphereF.mat');
    save(outFile, 'QNM', 'all_w', 'iED', 'iEQ', 'd2_ED', 'XZ_map', 'diagInfo', '-v7.3');
    fprintf('  Saved Dual-LD PML cache: %s\n', outFile);
    ModelUtil.remove('FUSION_SphereF_DualPML');
    info = diagInfo;
end

%% ========================================================================
%  2. 3D Plasmonic Structures (NanorodF, BowtieF, DolmenF, CubesubstrateF)
% =========================================================================
function info = extract_3D_plasmonic_DualPML(modelName, cacheDir, refDir)
    import com.comsol.model.util.*
    t_total = tic;

    switch modelName
        case 'NanorodF'
            [model, cfg] = build_NanorodF_DualPML();
            [QNM, FieldMapRaw, diagInfo] = extract_dual_pml_3d_QNMs(model, cfg);
            Phy = cfg.Phy; Mat = cfg.Mat;
            Comp.lambda = linspace(700e-9, 1200e-9, 2000);
            Comp.omegav = 2 * pi * Phy.c ./ Comp.lambda;
            Comp.K = [1 0 0]; Comp.E = [0 0 1];
            k_bg = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', zeros(size(p_inc)), 'y', zeros(size(p_inc)), 'z', p_inc);
            refFile = fullfile(refDir, 'rodCOMSOL.mat');
            if exist(refFile, 'file'), Rref = load(refFile); COMSOL_ref = Rref.AAA; else, COMSOL_ref = []; end
            n_rank_keep = 1; as = (150e-9)^2;

        case 'BowtieF'
            [model, cfg] = build_BowtieF_DualPML();
            % Targeted multi-shift extraction on low-loss plasmonic modes (avoids PML branch cut!)
            nfactor = cfg.Mat.nfactor;
            fn_THz  = nfactor / (2 * pi * 1e12);
            e1   = model.sol('sol1').feature('e1');
            eig1 = model.study('std1').feature('eig');

            shifts_f = [0.345 + 0.012i, 0.560 + 0.004i, 0.595 + 0.003i, 0.630 + 0.002i];
            neigs_f  = [4,              8,              8,              10];
            Q_list = cell(1, numel(shifts_f));
            M_list = cell(1, numel(shifts_f));
            t_solve_tot = 0;
            for s = 1:numel(shifts_f)
                sh_val = shifts_f(s) * fn_THz;
                sh_str = sprintf('(%.8g+%.8g*j) [THz]', real(sh_val), imag(sh_val));
                eig1.set('neigs', neigs_f(s)); eig1.set('shift', sh_str);
                e1.set('neigs', neigs_f(s));   e1.set('shift', sh_str);
                fprintf('  -> BowtieF Shift %d/%d: %.3f+%.3fi*wp (neigs=%d)...\n', ...
                    s, numel(shifts_f), real(shifts_f(s)), imag(shifts_f(s)), neigs_f(s));
                [Qs, FMs, dInfo] = extract_dual_pml_3d_QNMs(model, cfg);
                Q_list{s} = Qs; M_list{s} = FMs;
                t_solve_tot = t_solve_tot + dInfo.time_solve;
            end
            [QNM, FieldMapRaw] = merge_dedup_3d_QNMs(Q_list, M_list, cfg.Mat.nfactor);
            diagInfo = struct('time_solve', t_solve_tot, 'n_kept_modes', numel(QNM.omega), 'scat_vol', QNM.sym_factor*sum(QNM.mesh_vol));
            Phy = cfg.Phy; Mat = cfg.Mat;
            Comp.omegav = linspace(0.20, 0.65, 2000) * nfactor;
            Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
            Comp.K = [0 0 1]; Comp.E = [1 0 0];
            k_bg = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', p_inc, 'y', zeros(size(p_inc)), 'z', zeros(size(p_inc)));
            refFile = fullfile(refDir, 'BowtieCOMSOL.mat');
            if exist(refFile, 'file'), Rref = load(refFile); COMSOL_ref = Rref.AAA; else, COMSOL_ref = []; end
            n_rank_keep = 12; as = (138e-9)^2;

        case 'DolmenF'
            [model, cfg] = build_DolmenF_DualPML();
            [QNM, FieldMapRaw, diagInfo] = extract_dual_pml_3d_QNMs(model, cfg);
            Phy = cfg.Phy; Mat = cfg.Mat;
            nfactor = Mat.nfactor;
            Comp.omegav = linspace(0.15, 0.28, 2000) * nfactor;
            Comp.lambda = 2 * pi * Phy.c ./ Comp.omegav;
            Comp.K = [0 0 1]; Comp.E = [2 1 0] / sqrt(5);
            k_bg = Comp.omegav / Phy.c * sqrt(Mat.eps_b);
            p_inc = exp(1i * k_bg .* (Comp.K * QNM.coord).');
            E_inc = struct('x', p_inc * Comp.E(1), 'y', p_inc * Comp.E(2), 'z', zeros(size(p_inc)));
            refFile = fullfile(refDir, 'DolmenCOMSOL.mat');
            if exist(refFile, 'file'), Rref = load(refFile); COMSOL_ref = Rref.AAA; else, COMSOL_ref = []; end
            n_rank_keep = 3; as = (150e-9)^2;

        case 'CubesubstrateF'
            [model, cfg] = build_CubesubstrateF_DualPML();
            [QNM, FieldMapRaw, diagInfo] = extract_dual_pml_3d_QNMs(model, cfg);
            Phy = cfg.Phy; Mat = cfg.Mat;
            Comp.lambda = linspace(550e-9, 750e-9, 2000);
            Comp.omegav = 2 * pi * Phy.c ./ Comp.lambda;
            Comp.K = [0 0 1]; Comp.E = 1;
            % Exact analytical 3-layer Fresnel background field (ZERO MAN 8.3!)
            au = cfg.Au_params;
            ml_cfg = struct('theta_deg', 55, 'phi_deg', 90, 'eps1', 1.0, 'eps2', 2.25, ...
                            't_gap', 8e-9, 'zin', 100e-9, 'pol', 'tm');
            ml_cfg.eps3_fun = @(w) au.eps_inf * (1 ...
                - au.wp1^2 ./ (w.^2 - au.w01^2 - 1i * w * au.gam1) ...
                - au.wp2^2 ./ (w.^2 - au.w02^2 - 1i * w * au.gam2));
            E_inc = compute_multilayer_bg_field(QNM.coord, Comp.omegav, ml_cfg);
            refFile = fullfile(refDir, 'CubeCOMSOL.mat');
            if exist(refFile, 'file'), Rref = load(refFile); COMSOL_ref = Rref.COMSOL_ref; else, COMSOL_ref = []; end
            n_rank_keep = 3; as = (138e-9)^2;
    end

    % Rank extracted QNMs by peak static extinction contribution |extmodes_m(omega)|
    n_modes = numel(QNM.omega);
    all_idx = (1:n_modes).';
    P_stat = struct('Mp', 0, 'Omega', 0.01*Mat.nfactor, 'n_floquet', 2, ...
                    'Mr', 0, 'include_conj', true, 'exact_conv', true, 'verbose', false);
    F_stat = Fmatrix(QNM, P_stat, all_idx);
    Exc_s  = Calculate_Excitation(QNM, all_idx, Comp, Mat, Phy, F_stat, P_stat, E_inc);
    % Score each positive mode (first n_modes rows of extmodes) by peak |extmodes|
    peak_amp = max(abs(Exc_s.extmodes(1:n_modes, :)), [], 2);
    [~, alpham_rank] = sort(peak_amp, 'descend');

    % Verify static reconstruction against COMSOL reference!
    keep_idx = alpham_rank(1:min(n_rank_keep, n_modes));
    F_sub  = Fmatrix(QNM, P_stat, keep_idx);
    Exc_k  = Calculate_Excitation(QNM, keep_idx, Comp, Mat, Phy, F_sub, P_stat, E_inc);
    Exch_k = Calculate_exchange(QNM, keep_idx, Comp, Mat, Phy, F_sub, P_stat, Exc_k);
    sig_k  = compute_floquet_scattering(Exc_k, Exch_k, P_stat, as);
    if ~isempty(COMSOL_ref)
        sig_qnm_ref = interp1(Comp.omegav, real(sig_k{3}), COMSOL_ref(1,:), 'linear', 'extrap');
        l2_stat = norm(sig_qnm_ref - COMSOL_ref(2,:)/as) / norm(COMSOL_ref(2,:)/as);
    else
        l2_stat = NaN;
    end

    fprintf('  [%s] Top %d Dual-LD PML poles (w/wp):\n', modelName, numel(keep_idx));
    for m = 1:numel(keep_idx)
        wm = QNM.omega(keep_idx(m)) / Mat.nfactor;
        fprintf('    #%d (idx %2d): %.5f %+.5fi  (eta_PML = %.3f, peak|alpha| = %.3e)\n', ...
            m, keep_idx(m), real(wm), imag(wm), QNM.eta_PML(keep_idx(m)), peak_amp(keep_idx(m)));
    end
    fprintf('  [%s] Static reconstruction vs COMSOL ref (%d modes): L2 err = %.2f%%\n', ...
        modelName, numel(keep_idx), 100 * l2_stat);

    % Reorder FieldMap to match top ranked modes
    FieldMap = struct();
    FieldMap.plane    = FieldMapRaw.plane;
    FieldMap.U_nm     = FieldMapRaw.U_nm;
    FieldMap.V_nm     = FieldMapRaw.V_nm;
    FieldMap.mode_ids = keep_idx(:)';
    FieldMap.Eabs     = cell(1, numel(keep_idx));
    for m = 1:numel(keep_idx)
        FieldMap.Eabs{m} = FieldMapRaw.Eabs_all{keep_idx(m)};
    end

    diagInfo.l2_static_err  = l2_stat;
    diagInfo.time_extract_s = toc(t_total);
    diagInfo.pml_type       = 'Causal 2nd-Order Dual-LD PML (Pure-emw)';

    outFile = fullfile(cacheDir, ['Cache_' modelName '.mat']);
    if strcmp(modelName, 'CubesubstrateF')
        save(outFile, 'QNM', 'Mat', 'Phy', 'Comp', 'E_inc', 'alpham_rank', 'FieldMap', 'COMSOL_ref', 'diagInfo', '-v7.3');
    else
        save(outFile, 'QNM', 'Mat', 'Phy', 'Comp', 'alpham_rank', 'FieldMap', 'COMSOL_ref', 'diagInfo', '-v7.3');
    end
    fprintf('  Saved Dual-LD PML cache: %s\n', outFile);

    try ModelUtil.remove(['FUSION_' modelName '_DualPML']); catch, end
    info = diagInfo;
end

function [Q_out, FM_out] = merge_dedup_3d_QNMs(Q_list, M_list, nfactor)
    Q_out  = Q_list{1};
    FM_out = M_list{1};
    w_vol  = Q_out.mesh_vol;

    for s = 2:numel(Q_list)
        Qs = Q_list{s}; Ms = M_list{s};
        for k = 1:numel(Qs.omega)
            wk = Qs.omega(k);
            is_dup = false;
            near = find(abs(Q_out.omega - wk) / nfactor < 2e-3);
            for id = near.'
                ip = sum((conj(Q_out.Ex(id,:)).*Qs.Ex(k,:) + conj(Q_out.Ey(id,:)).*Qs.Ey(k,:) + conj(Q_out.Ez(id,:)).*Qs.Ez(k,:)) .* w_vol);
                n1 = sqrt(sum((abs(Q_out.Ex(id,:)).^2 + abs(Q_out.Ey(id,:)).^2 + abs(Q_out.Ez(id,:)).^2) .* w_vol));
                n2 = sqrt(sum((abs(Qs.Ex(k,:)).^2 + abs(Qs.Ey(k,:)).^2 + abs(Qs.Ez(k,:)).^2) .* w_vol));
                if abs(ip) / (n1*n2 + 1e-30) > 0.96
                    is_dup = true; break;
                end
            end
            if is_dup, continue; end
            Q_out.omega(end+1,1)   = wk;
            Q_out.lambda(end+1,1)  = Qs.lambda(k);
            Q_out.eps(end+1,1)     = Qs.eps(k);
            Q_out.QN_raw(end+1,1)  = Qs.QN_raw(k);
            Q_out.eta_PML(end+1,1) = Qs.eta_PML(k);
            Q_out.solnum(end+1,1)  = Qs.solnum(k);
            flds = {'Ex','Ey','Ez','Hx','Hy','Hz','Px','Py','Pz','Jx','Jy','Jz'};
            for jf = 1:numel(flds)
                fn = flds{jf};
                Q_out.(fn)(end+1, :) = Qs.(fn)(k, :);
            end
            FM_out.Eabs_all{end+1} = Ms.Eabs_all{k};
            FM_out.mode_ids(end+1) = numel(Q_out.omega);
        end
    end
end
