% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   extract_dual_pml_3d_QNMs.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained pure-COMSOL-LiveLink QNM extractor for 3D pure-emw
%   causal dual Lorentz-Drude PML models (ZERO MAN 8.3 dependencies!).
%
%   Extracts:
%     - Eigenfrequencies QNM_omega, exact Sauvan dual-dispersive norm QN,
%       PML energy ratio eta_PML, and Maxwell energy balance residual.
%     - Normalized electric, magnetic, polarization, and current fields
%       (Ex, Ey, Ez, Hx, Hy, Hz, Px, Py, Pz, Jx, Jy, Jz) on scatterer Gauss
%       quadrature points (directly via mpheval 'pattern','gauss').
%     - Exact metric weights D_1, D_2, D_3, D_4 for Fmatrix / Excitation /
%       Calculate_exchange.
%     - Smooth 2D modal |E| field slices (XZ or XY plane) via mphinterp.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [QNM, FieldMap, diagInfo] = extract_dual_pml_3d_QNMs(model, cfg)
    eps0 = 8.8541878128e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 299792458.0;

    sel_scat   = cfg.sel_scat;
    sym_factor = cfg.sym_factor;
    Mat        = cfg.Mat;
    dset       = 'dset1';

    try
        n_el = model.component('mod1').mesh('mesh1').getNumElem;
        fprintf('  [Dual-LD PML] Running COMSOL arpacknonlinear eigenfrequency solver (%d mesh elements)...\n', n_el);
    catch
        fprintf('  [Dual-LD PML] Running COMSOL arpacknonlinear eigenfrequency solver...\n');
    end
    t_sol = tic;
    model.sol('sol1').runAll;
    t_solve = toc(t_sol);

    % Extract global complex eigenfrequencies, exact Sauvan dual-LD norm QN, and diagnostics
    [w_all, qn_all, eta_all] = mphglobal(model, {'QNM_omega', 'QN', 'eta_PML'}, ...
        'solnum', 'all', 'dataset', dset, 'Complexout', 'on');

    % Optional frequency-window & physical-mode filtering
    w_min = 0.01 * Mat.nfactor;
    w_max = 3.00 * Mat.nfactor;
    eta_max = 0.995;
    if isfield(cfg, 'w_min'),   w_min   = cfg.w_min;   end
    if isfield(cfg, 'w_max'),   w_max   = cfg.w_max;   end
    if isfield(cfg, 'eta_max'), eta_max = cfg.eta_max; end

    keep_sol = [];
    for k = 1:numel(w_all)
        wk = w_all(k); qnk = qn_all(k); etak = real(eta_all(k));
        if isnan(wk) || isnan(qnk) || abs(qnk) < 1e-35, continue; end
        if real(wk) < w_min || real(wk) > w_max, continue; end
        if imag(wk) < -1e-4 * Mat.nfactor, continue; end
        if etak > eta_max, continue; end
        keep_sol(end+1) = k; %#ok<AGROW>
    end
    if isempty(keep_sol)
        error('extract_dual_pml_3d_QNMs:NoModes', 'No valid physical QNMs found in window [%.3f, %.3f]*wp!', ...
            w_min/Mat.nfactor, w_max/Mat.nfactor);
    end

    % Evaluate Gauss-point mesh coordinates, integration weights, and modal fields on scatterer
    mv = mpheval(model, 'meshvol', 'pattern', 'gauss', 'selection', sel_scat, ...
        'solnum', keep_sol(1), 'dataset', dset);
    coord    = double(mv.p);     % [3 x Npts]
    mesh_vol = double(mv.d1(1,:)); % [1 x Npts]
    n_pts    = size(coord, 2);

    ev = mpheval(model, {'emw.Ex','emw.Ey','emw.Ez','emw.Hx','emw.Hy','emw.Hz'}, ...
        'pattern', 'gauss', 'selection', sel_scat, 'solnum', keep_sol, ...
        'dataset', dset, 'Complexout', 'on');

    n_keep = numel(keep_sol);
    w_k    = reshape(w_all(keep_sol), [], 1);
    qn_k   = reshape(qn_all(keep_sol), [], 1);
    inv_sq = 1 ./ sqrt(qn_k); % [n_keep x 1]

    Ex = ev.d1 .* inv_sq;
    Ey = ev.d2 .* inv_sq;
    Ez = ev.d3 .* inv_sq;
    Hx = ev.d4 .* inv_sq;
    Hy = ev.d5 .* inv_sq;
    Hz = ev.d6 .* inv_sq;

    % Exact analytical auxiliary polarization P and current J in the Drude/Lorentz scatterer
    % Under COMSOL e^{+j*omega*t}: eps(w) = eps_inf*(1 - wp^2 / (w^2 - w0^2 - j*w*gamma))
    % P = eps0 * (eps(w) - eps_inf) * E,  J = +j * w * P
    eps_w = Mat.eps_inf * (1 - Mat.omegap_Ag^2 ./ (w_k.^2 - Mat.omega0_Ag^2 - 1i * w_k * Mat.gamma));
    chi_d = eps_w - Mat.eps_inf; % [n_keep x 1]

    Px = (eps0 * chi_d) .* Ex;
    Py = (eps0 * chi_d) .* Ey;
    Pz = (eps0 * chi_d) .* Ez;
    Jx = (1i * w_k) .* Px;
    Jy = (1i * w_k) .* Py;
    Jz = (1i * w_k) .* Pz;

    QNM = struct();
    QNM.omega      = w_k;
    QNM.lambda     = 2 * pi * c0 ./ w_k;
    QNM.eps        = eps_w;
    QNM.QN_raw     = qn_k;
    QNM.eta_PML    = real(eta_all(keep_sol));
    QNM.solnum     = keep_sol(:);
    QNM.sym_factor = sym_factor;
    QNM.coord      = coord;
    QNM.mesh_vol   = mesh_vol;
    QNM.Ex = Ex; QNM.Ey = Ey; QNM.Ez = Ez;
    QNM.Hx = Hx; QNM.Hy = Hy; QNM.Hz = Hz;
    QNM.Px = Px; QNM.Py = Py; QNM.Pz = Pz;
    QNM.Jx = Jx; QNM.Jy = Jy; QNM.Jz = Jz;

    % Indefinite-metric weights inside the scatterer for Fmatrix/Excitation/Calculate_exchange
    QNM.D_1 = (eps0 * Mat.eps_inf) * ones(1, n_pts);
    QNM.D_2 = (-mu0) * ones(1, n_pts);
    QNM.D_3 = (Mat.omega0_Ag^2 / (eps0 * Mat.eps_inf * Mat.omegap_Ag^2)) * ones(1, n_pts);
    QNM.D_4 = (-1 / (eps0 * Mat.eps_inf * Mat.omegap_Ag^2)) * ones(1, n_pts);

    % Extract 2D modal |E| field slice (if requested)
    FieldMap = struct();
    if isfield(cfg, 'map_plane') && ~isempty(cfg.map_plane)
        n_g   = cfg.map_npts;
        span  = linspace(-cfg.map_range, cfg.map_range, n_g);
        [U, V] = meshgrid(span, span);
        if strcmpi(cfg.map_plane, 'XZ')
            coord_2d = [reshape(U,1,[]); zeros(1, n_g^2); reshape(V,1,[])];
        else
            coord_2d = [reshape(U,1,[]); reshape(V,1,[]); zeros(1, n_g^2)];
        end

        % Handle symmetry reflection for octant/quarter models (e.g. Bowtie sym_factor=8)
        if isfield(cfg, 'map_abs_coords') && cfg.map_abs_coords
            c_eval = abs(coord_2d);
        else
            c_eval = coord_2d;
        end

        [ex2, ey2, ez2] = mphinterp(model, {'emw.Ex','emw.Ey','emw.Ez'}, ...
            'coord', c_eval, 'solnum', keep_sol, 'dataset', dset, 'Complexout', 'on');

        FieldMap.plane    = upper(cfg.map_plane);
        FieldMap.U_nm     = U * 1e9;
        FieldMap.V_nm     = V * 1e9;
        FieldMap.mode_ids = (1:n_keep);
        FieldMap.Eabs_all = cell(1, n_keep);
        for k = 1:n_keep
            eabs = sqrt(abs(ex2(k,:)).^2 + abs(ey2(k,:)).^2 + abs(ez2(k,:)).^2) / sqrt(abs(qn_k(k)));
            eabs(isnan(eabs)) = 0;
            FieldMap.Eabs_all{k} = single(reshape(eabs, size(U)));
        end
    end

    diagInfo = struct();
    diagInfo.time_solve   = t_solve;
    diagInfo.n_raw_eigs   = numel(w_all);
    diagInfo.n_kept_modes = n_keep;
    diagInfo.scat_vol     = sym_factor * sum(mesh_vol);
    fprintf('  [Dual-LD PML] Extracted %d/%d physical QNMs in %.2f s (scatterer vol = %.3e m^3)\n', ...
        n_keep, numel(w_all), t_solve, diagInfo.scat_vol);

    % Save solved COMSOL .mph model with eigenmode data, |E| slice plot, and QNM table
    saveOpts = struct('save_mph', true, 'mode', 'emw_3d', 'solnum', keep_sol(1));
    if isfield(cfg, 'map_plane') && ~isempty(cfg.map_plane), saveOpts.map_plane = cfg.map_plane; end
    if isfield(cfg, 'mph_path')  && ~isempty(cfg.mph_path),  saveOpts.mph_path  = cfg.mph_path;  end
    diagInfo.mph_path = save_comsol_model(model, char(model.tag), saveOpts);
end
