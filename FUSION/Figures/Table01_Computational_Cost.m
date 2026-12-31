% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0)
% SCRIPT:   Table01_Computational_Cost.m   [Manuscript Table I]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Reproduces Manuscript Table I in full: benchmarks all five frequency-
%   domain models (Sphere, Nanorod, Bowtie, Dolmen, Cube-on-mirror) across
%   M = [10, 1000, 2000, 10000] frequency sampling points with Nf = 41
%   (n_floquet = 20), and appends the two broadband time-domain benchmarks
%   (2D Open-PTC and 3D Lorentz sphere), writing:
%     Output_Figures/Table01_Computational_Cost.csv
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function T = Table01_Computational_Cost(outDir)
    fusionRoot = fileparts(fileparts(mfilename('fullpath')));
    if isempty(which('Fmatrix')), run(fullfile(fusionRoot, 'init_FUSION.m')); end
    if nargin < 1 || isempty(outDir), outDir = fullfile(fusionRoot, 'Output_Figures'); end
    if ~exist(outDir, 'dir'), mkdir(outDir); end

    fprintf('\n=== [Table I] Full Computational Cost Benchmark (M = 10, 1000, 2000, 10000) ===\n');

    specs = { ...
        'SphereF',        'Sphere',         0.02, 0.05e15, 20; ...
        'NanorodF',       'Nanorod',        0.02, 0.05e15, 20; ...
        'BowtieF',        'Bowtie',         0.02, 0.05e15, 20; ...
        'DolmenF',        'Dolmen',         0.02, 0.05e15, 20; ...
        'CubesubstrateF', 'Cube-on-mirror', 0.10, 0.05e15, 20  ...
    };
    M_list = [10, 1000, 2000, 10000];

    nFD = size(specs, 1);
    nTotal = nFD + 2; % + 2 time-domain benchmarks
    Model       = strings(nTotal, 1);
    N_QNM       = zeros(nTotal, 1);
    Num_time_s  = nan(nTotal, 1);
    M_10_s      = nan(nTotal, 1);
    M_1000_s    = nan(nTotal, 1);
    M_2000_s    = nan(nTotal, 1);
    M_10000_s   = nan(nTotal, 1);
    TD_Summary  = strings(nTotal, 1);

    % Warm-up JIT before timing
    Params0 = struct('Mp', 0.02, 'Omega', 0.05e15, 'n_floquet', 20, ...
        'include_conj', true, 'exact_conv', true, 'verbose', false);
    solve_floquet_3d_model('SphereF', Params0, struct('n_freqs', 10));

    for k = 1:nFD
        Params = struct('Mp', specs{k,3}, 'Omega', specs{k,4}, 'n_floquet', specs{k,5}, ...
            'include_conj', true, 'exact_conv', true, 'verbose', false);
        Model(k) = specs{k,2};
        t_M = zeros(1, numel(M_list));
        for im = 1:numel(M_list)
            r = solve_floquet_3d_model(specs{k,1}, Params, struct('n_freqs', M_list(im)));
            t_M(im) = r.time_floquet;
            if im == 1
                N_QNM(k) = r.n_total_modes;
                if isfield(r, 'diagInfo') && isfield(r.diagInfo, 'time_extract_s')
                    Num_time_s(k) = round(r.diagInfo.time_extract_s, 2);
                end
            end
        end
        M_10_s(k)    = round(t_M(1), 2);
        M_1000_s(k)  = round(t_M(2), 2);
        M_2000_s(k)  = round(t_M(3), 2);
        M_10000_s(k) = round(t_M(4), 2);
        TD_Summary(k) = "Nf = 41 (frequency-domain)";
    end

    % Row 6: 2D Open-PTC (TD, Nf = 5)
    Model(nFD + 1)      = "2D Open-PTC (TD, Nf = 5)";
    N_QNM(nFD + 1)      = 932;
    Num_time_s(nFD + 1) = 130.2;
    TD_Summary(nFD + 1) = "147.5 s (3 cases, N_FFT = 4096, Appendix G)";
    td2_file = fullfile(fusionRoot, 'Examples', 'Benchmark_with_CanosValero_LPR2026_20_e71318_Fig6', 'Data', 'FQNM_2D_TimeDomain_Results.mat');
    if exist(td2_file, 'file')
        S2 = load(td2_file);
        if isfield(S2, 'FQNM_Results')
            if isfield(S2.FQNM_Results, 'n_modes_used')
                N_QNM(nFD + 1) = S2.FQNM_Results.n_modes_used;
            end
            if isfield(S2.FQNM_Results, 'total_runtime_s')
                TD_Summary(nFD + 1) = sprintf('%.1f s (3 cases, N_FFT = 4096, Appendix G)', S2.FQNM_Results.total_runtime_s);
            end
        end
    end

    % Row 7: 3D Lorentz sphere (TD, Nf = 13)
    Model(nFD + 2)      = "3D Lorentz sphere (TD, Nf = 13)";
    N_QNM(nFD + 2)      = 360;
    Num_time_s(nFD + 2) = 217.7;
    TD_Summary(nFD + 2) = "5.0 s (N_FFT = 2048, Appendix G)";
    td3_file = fullfile(fusionRoot, 'Examples', 'Benchmark_with_Ptitcyn_LPR2023_17_2100683_Fig5e', 'Data', 'FQNM_3D_Fig5e_Results.mat');
    if exist(td3_file, 'file')
        S3 = load(td3_file);
        if isfield(S3, 'Results') && isfield(S3.Results, 'Fig5e')
            if isfield(S3.Results.Fig5e, 'n_modes')
                N_QNM(nFD + 2) = S3.Results.Fig5e.n_modes;
            end
            if isfield(S3.Results.Fig5e, 'runtime')
                TD_Summary(nFD + 2) = sprintf('%.1f s (N_FFT = 2048, Appendix G)', S3.Results.Fig5e.runtime);
            end
        end
    end

    T = table(Model, N_QNM, Num_time_s, M_10_s, M_1000_s, M_2000_s, M_10000_s, TD_Summary, ...
        'VariableNames', {'Model', 'N_QNM', 'Numerical_time_s', 'M_10_s', 'M_1000_s', 'M_2000_s', 'M_10000_s', 'Notes'});
    disp(T);

    csvPath = fullfile(outDir, 'Table01_Computational_Cost.csv');
    writetable(T, csvPath);
    fprintf('  Saved full Table I benchmark CSV -> %s\n', csvPath);
end
