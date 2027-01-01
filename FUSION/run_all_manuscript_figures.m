% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% SCRIPT:   run_all_manuscript_figures.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   ONE-CLICK reproduction of ALL 11 computational figures (Figs. 2–12)
%   and Table I of the revised Physical Review E manuscript (EX12592/Sun):
%
%     Fig. 2  -> Fig02_Sphere_HighFreqMod.m
%     Fig. 3  -> Fig03_Sphere_LowFreqMod.m
%     Fig. 4  -> Fig04_Complex3D_Nanorod_Bowtie_Dolmen.m
%     Fig. 5  -> Fig05_ComplexBg_CubeOnMirror.m
%     Fig. 6  -> Fig06_2D_OpenPTC_TimeDomain.m
%     Fig. 7  -> Fig07_3D_LorentzSphere_TimeDomain.m
%     Fig. 8  -> Fig08_StaticVal_Sphere.m
%     Fig. 9  -> Fig09_StaticVal_Nanorod.m
%     Fig. 10 -> Fig10_StaticVal_Bowtie.m
%     Fig. 11 -> Fig11_StaticVal_Dolmen.m
%     Fig. 12 -> Fig12_StaticVal_CubeOnMirror.m
%     Table I -> Table01_Computational_Cost.m
%
%   100% SELF-CONTAINED: ZERO external MAN 8.3 dependency, ZERO built-in
%   pml1, ZERO WeakFormPDE. All static QNM bases are extracted with our
%   causal dual dispersive PML (run_extract_all_dual_pml_QNMs.m; full
%   derivations in Y. Sun & G. Hu, in preparation) and cached in
%   FUSION/Cached_Data/ and FUSION/Examples/.../Data/.
%   Every figure exports as true vector PDF + 400-DPI PNG with strictly
%   column- and row-aligned ~10 pt Times New Roman panel labels.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function report = run_all_manuscript_figures(outDir)
    t_master = tic;
    fusionRoot = init_FUSION();
    if nargin < 1 || isempty(outDir)
        outDir = fullfile(fusionRoot, 'Output_Figures');
    end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n===========================================================================\n');
    fprintf('  FUSION v3.0 (Standalone Causal Dual-LD PML) — ONE-CLICK MANUSCRIPT SUITE\n');
    fprintf('  Output directory: %s\n', outDir);
    fprintf('===========================================================================\n');

    tasks = { ...
        'Fig. 2  (Sphere High-Freq Mod)',        @() Fig02_Sphere_HighFreqMod(outDir); ...
        'Fig. 3  (Sphere Low-Freq Mod)',         @() Fig03_Sphere_LowFreqMod(outDir); ...
        'Fig. 4  (Nanorod / Bowtie / Dolmen)',   @() Fig04_Complex3D_Nanorod_Bowtie_Dolmen(outDir); ...
        'Fig. 5  (Cube on Mirror Substrate)',    @() Fig05_ComplexBg_CubeOnMirror(outDir); ...
        'Fig. 6  (2D Open-PTC Time-Domain)',     @() Fig06_2D_OpenPTC_TimeDomain(outDir); ...
        'Fig. 7  (3D Lorentz Sphere Time-Dom.)', @() Fig07_3D_LorentzSphere_TimeDomain(outDir); ...
        'Fig. 8  (Static Val: Sphere)',          @() Fig08_StaticVal_Sphere(outDir); ...
        'Fig. 9  (Static Val: Nanorod)',         @() Fig09_StaticVal_Nanorod(outDir); ...
        'Fig. 10 (Static Val: Bowtie)',          @() Fig10_StaticVal_Bowtie(outDir); ...
        'Fig. 11 (Static Val: Dolmen)',          @() Fig11_StaticVal_Dolmen(outDir); ...
        'Fig. 12 (Static Val: Cube on Mirror)',  @() Fig12_StaticVal_CubeOnMirror(outDir); ...
        'Table I (Computational Cost)',          @() Table01_Computational_Cost(outDir) ...
    };

    nTasks = size(tasks, 1);
    report = struct('name', {}, 'status', {}, 'elapsed_s', {}, 'error', {});
    isDesktop = usejava('desktop');

    for k = 1:nTasks
        if ~isDesktop, close all force; end
        t_k = tic;
        report(k).name = tasks{k, 1};
        try
            tasks{k, 2}();
            if ~isDesktop, close all force; end
            report(k).status    = 'PASS';
            report(k).elapsed_s = toc(t_k);
            report(k).error     = '';
        catch ME
            if ~isDesktop, close all force; end
            report(k).status    = 'FAIL';
            report(k).elapsed_s = toc(t_k);
            report(k).error     = ME.message;
            fprintf(2, '  [FAIL] %s: %s\n', tasks{k, 1}, ME.message);
        end
    end

    total_s = toc(t_master);
    nPass   = sum(strcmp({report.status}, 'PASS'));
    fprintf('\n===========================================================================\n');
    fprintf('  FUSION v3.0 SUITE SUMMARY: %d / %d PASSED  (Total time: %.2f s)\n', nPass, nTasks, total_s);
    fprintf('---------------------------------------------------------------------------\n');
    for k = 1:nTasks
        fprintf('  [%4s] %-38s  (%6.2f s)\n', report(k).status, report(k).name, report(k).elapsed_s);
        if strcmp(report(k).status, 'FAIL') && ~isempty(report(k).error)
            fprintf('         -> Error: %s\n', strrep(report(k).error, newline, ' '));
        end
    end
    fprintf('===========================================================================\n\n');
end
