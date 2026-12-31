% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% SCRIPT:   Fig06_2D_OpenPTC_TimeDomain.m   [Manuscript Fig. 6]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Reproduces Manuscript Fig. 6: 2D non-dispersive dielectric Open-PTC
%   cavity (Canos Valero et al., LPR 20, e71318, 2026, Fig. 6(c)), solved
%   via FUSION v3.0 Causal 2D Cylindrical Dual-LD PML QNM basis + exact
%   1/eps(t) chain-rule Floquet Hamiltonian + 2D Hankel Green's function +
%   Bromwich-shifted IDFT across eps = 0, 0.472, and 1.0.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function Fig06_2D_OpenPTC_TimeDomain(outDir)
    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    if isempty(which('Fmatrix')), run(fullfile(fusionRoot, 'init_FUSION.m')); end
    if nargin < 1 || isempty(outDir), outDir = fullfile(fusionRoot, 'Output_Figures'); end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n=== [Fig. 6] 2D Open-PTC Time-Domain External Field (Canos Valero et al., LPR 2026) ===\n');

    benchDir    = fullfile(fusionRoot, 'Examples', 'Benchmark_with_CanosValero_LPR2026_20_e71318_Fig6');
    benchScript = fullfile(benchDir, 'Scripts', 'run_benchmark_CanosValero_LPR2026_Fig6.m');
    benchData   = fullfile(benchDir, 'Data');

    run_script_safe(benchScript);

    srcPng = fullfile(benchData, 'Benchmark_CanosValero_LPR2026_Fig6_TimeDomain.png');
    srcPdf = fullfile(benchData, 'Benchmark_CanosValero_LPR2026_Fig6_TimeDomain.pdf');
    if exist(srcPng, 'file'), copyfile(srcPng, fullfile(outDir, 'Fig06_2D_OpenPTC_TimeDomain.png')); end
    if exist(srcPdf, 'file'), copyfile(srcPdf, fullfile(outDir, 'Fig06_2D_OpenPTC_TimeDomain.pdf')); end

    fprintf('  Saved Fig06_2D_OpenPTC_TimeDomain (.png/.pdf)\n');
end
