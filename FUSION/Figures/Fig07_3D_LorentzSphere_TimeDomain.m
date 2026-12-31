% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% SCRIPT:   Fig07_3D_LorentzSphere_TimeDomain.m   [Manuscript Fig. 7]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Reproduces Manuscript Fig. 7: 3D time-varying dispersive Lorentz sphere
%   under pulsed excitation (Ptitcyn et al., LPR 17, 2100683, 2023,
%   Fig. 5(e), Ms = 0.9, omega_m = omega_n/2), solved via FUSION v3.0
%   Causal Spherical Dual-LD PML QNM basis + Block-Thomas sparse Floquet
%   resolvent + 3D dyadic Green's function + causal IDFT.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function Fig07_3D_LorentzSphere_TimeDomain(outDir)
    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    if isempty(which('Fmatrix')), run(fullfile(fusionRoot, 'init_FUSION.m')); end
    if nargin < 1 || isempty(outDir), outDir = fullfile(fusionRoot, 'Output_Figures'); end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n=== [Fig. 7] 3D Dispersive Lorentz Sphere Time-Domain (Ptitcyn et al., LPR 2023 Fig. 5e) ===\n');

    benchDir    = fullfile(fusionRoot, 'Examples', 'Benchmark_with_Ptitcyn_LPR2023_17_2100683_Fig5e');
    benchScript = fullfile(benchDir, 'Scripts', 'run_benchmark_Ptitcyn_LPR2023_Fig5e.m');
    benchData   = fullfile(benchDir, 'Data');

    run_script_safe(benchScript);

    srcPng = fullfile(benchData, 'Benchmark_Ptitcyn_LPR2023_Fig5e.png');
    srcPdf = fullfile(benchData, 'Benchmark_Ptitcyn_LPR2023_Fig5e.pdf');
    if exist(srcPng, 'file'), copyfile(srcPng, fullfile(outDir, 'Fig07_3D_LorentzSphere_TimeDomain.png')); end
    if exist(srcPdf, 'file'), copyfile(srcPdf, fullfile(outDir, 'Fig07_3D_LorentzSphere_TimeDomain.pdf')); end

    fprintf('  Saved Fig07_3D_LorentzSphere_TimeDomain (.png/.pdf)\n');
end
