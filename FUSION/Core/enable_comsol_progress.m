function enabled = enable_comsol_progress(force_state)
% ENABLE_COMSOL_PROGRESS
% Enables the native COMSOL Multiphysics graphical progress bar window during
% interactive MATLAB Desktop LiveLink sessions while remaining completely safe
% in headless / matlab -batch runs and pure-MATLAB sessions without COMSOL.
%
% Usage:
%   enable_comsol_progress()       % auto-enables if usejava('desktop') && ~batchStartupOptionUsed
%   enable_comsol_progress(true)   % explicit enable
%   enable_comsol_progress(false)  % explicit disable
%
% Equation Reference: LiveLink interactive GUI feedback helper for COMSOL 6.4 FEM/QNM workflows.

    enabled = false;
    if nargin >= 1 && ~isempty(force_state)
        want_gui = logical(force_state);
    else
        want_gui = usejava('desktop') && ~batchStartupOptionUsed;
    end
    try
        com.comsol.model.util.ModelUtil.showProgress(want_gui);
        enabled = want_gui;
    catch
        % Pure-MATLAB session or COMSOL LiveLink not yet attached: safe no-op
    end
end
