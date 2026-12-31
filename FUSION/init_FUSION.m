% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0)
% MODULE:   init_FUSION.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   One-click MATLAB path initializer for the 100% standalone, self-
%   contained FUSION (Floquet qUasinormal-mode Solver for Inhomogeneous
%   Open Nanoresonators) package. ZERO dependency on external MAN 8.3!
%
% KEY FEATURES (v3.0):
%   1. Causal dual dispersive PML implemented purely in native COMSOL
%      emw/ewfd (ZERO WeakFormPDE, ZERO WeakContribution, ZERO built-in
%      pml1, ZERO MAN 8.3; full theory in Y. Sun & G. Hu, in preparation).
%   2. Zero-cost negative-frequency conjugate-twin QNM pairing and exact
%      product-rule frequency-domain exchange.
%   3. Pure-MATLAB exact Floquet-Mie solver, analytical three-layer
%      Fresnel background solver, and true vector PDF + 400-DPI PNG export.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu
%   Hu's Group of Nanophotonics, School of EEE, NTU, Singapore
%   Email: ycsun068@gmail.com / YUCHEN010@e.ntu.edu.sg
% LICENSE: GNU General Public License v3.0
% =========================================================================

function fusionRoot = init_FUSION()
    fusionRoot = fileparts(mfilename('fullpath'));

    % Add COMSOL LiveLink if installed (only needed when re-extracting QNMs)
    comsolPaths = { ...
        'D:\Program Files\COMSOL\COMSOL64\Multiphysics\mli', ...
        'C:\Program Files\COMSOL\COMSOL64\Multiphysics\mli', ...
        'C:\Program Files\COMSOL\COMSOL63\Multiphysics\mli', ...
        'C:\Program Files\COMSOL\COMSOL62\Multiphysics\mli' ...
    };
    for k = 1:numel(comsolPaths)
        if exist(comsolPaths{k}, 'dir')
            addpath(comsolPaths{k});
            break;
        end
    end

    % Register all standalone FUSION directories (ZERO external MAN 8.3!)
    addpath(fusionRoot);
    subDirs = { ...
        'Core', ...
        'Models', ...
        'Plot', ...
        'Figures', ...
        'Cached_Data', ...
        'Reference_Data', ...
        'Schematics', ...
        fullfile('Examples', 'Benchmark_with_CanosValero_LPR2026_20_e71318_Fig6', 'Scripts'), ...
        fullfile('Examples', 'Benchmark_with_Ptitcyn_LPR2023_17_2100683_Fig5e', 'Scripts') ...
    };
    for k = 1:numel(subDirs)
        p = fullfile(fusionRoot, subDirs{k});
        if exist(p, 'dir'), addpath(p); end
    end

    fprintf('[FUSION v3.0 — Standalone Self-Contained Package] Initialized: %s\n', fusionRoot);
    fprintf('  -> External MAN 8.3 dependency : NONE (100%% self-contained)\n');
    fprintf('  -> Open boundary truncation    : Causal dual dispersive PML (pure emw)\n');
    fprintf('  -> Negative-freq twin QNMs     : ENABLED by default (Fmatrix.m)\n');
    fprintf('  -> Exact product-rule exchange : ENABLED by default (Calculate_exchange.m)\n');
end
