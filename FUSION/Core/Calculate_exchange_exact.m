% =========================================================================
% PROJECT:  FLOQUET MODULATION
% MODULE:   Calculate_exchange_exact.m  (Compatibility Wrapper)
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Thin wrapper around the refactored vectorized Calculate_exchange.m with
%   Params.exact_conv = true enforced explicitly.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU GPL v3.0
% =========================================================================

function Exchange = Calculate_exchange_exact(QNM, Target_Indices, Comp, Mat, Phy, Floquet_Res, Params, Excitation)
%% >>>>>>>>>>>>>>>>>>>>>>>> [MODIFIED / OPTIMIZED: Thin Wrapper to Vectorized Calculate_exchange] >>>>>>>>>>>>>>>>>>>>>>>>
%  [HIGHLIGHT - YELLOW SECTION IN MATLAB EDITOR]
%  Change : Delegates directly to the accelerated Toeplitz-vectorized Calculate_exchange.m
%           with Params.exact_conv = true, avoiding duplicated code.
    Params.exact_conv = true;
    Exchange = Calculate_exchange(QNM, Target_Indices, Comp, Mat, Phy, Floquet_Res, Params, Excitation);
%% <<<<<<<<<<<<<<<<<<<<<<<< [END MODIFIED / OPTIMIZED] <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
end
