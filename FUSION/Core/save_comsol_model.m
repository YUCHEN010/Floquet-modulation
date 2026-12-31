% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   save_comsol_model.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Saves a built COMSOL Multiphysics model (.mph) to disk immediately
%   after model construction so users can open and inspect the geometry,
%   materials, causal dual dispersive PML, mesh, and study directly in the
%   COMSOL GUI.
%
%   Usage:
%     mphPath = save_comsol_model(model, model_tag, opts)
%
%   Options (all optional fields of struct opts):
%     opts.save_mph : [bool]   Save .mph after build (default: true).
%     opts.save_dir : [char]   Target directory (default: FUSION/Saved_Models).
%     opts.mph_path : [char]   Exact output file path (overrides save_dir).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function mphPath = save_comsol_model(model, model_tag, opts)
    if nargin < 2 || isempty(model_tag), model_tag = 'FUSION_COMSOL_Model'; end
    if nargin < 3 || isempty(opts),      opts      = struct();              end

    mphPath = '';
    if isfield(opts, 'save_mph') && ~isempty(opts.save_mph) && ~logical(opts.save_mph)
        return;
    end

    if isfield(opts, 'mph_path') && ~isempty(opts.mph_path)
        mphPath = char(opts.mph_path);
        outDir  = fileparts(mphPath);
    else
        if isfield(opts, 'save_dir') && ~isempty(opts.save_dir)
            outDir = char(opts.save_dir);
        else
            fusionRoot = fileparts(fileparts(mfilename('fullpath')));
            outDir     = fullfile(fusionRoot, 'Saved_Models');
        end
        safeTag = regexprep(char(model_tag), '[^\w\-\.]', '_');
        if ~endsWith(safeTag, '.mph', 'IgnoreCase', true)
            safeTag = [safeTag '.mph'];
        end
        mphPath = fullfile(outDir, safeTag);
    end

    if ~isempty(outDir) && ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    mphsave(model, mphPath);
    fprintf('  [FUSION] Saved COMSOL model -> %s\n', mphPath);
end
