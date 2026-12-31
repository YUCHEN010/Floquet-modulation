
% =========================================================================
% PROJECT:  FLOQUET MODULATION
% MODULE:   Floquet_Mie_Theory_Core.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   This software implements a  hybrid analytical-numerical framework for 
%   simulating time-modulated (Floquet) systems
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu
%   Hu's Group of Nanophotonics, School of EEE, NTU
%   Nanyang Technological University (NTU), Singapore
%   Email: ycsun068@gmail.com / YUCHEN010@e.ntu.edu.sg
%
% LICENSE:
%   This program is free software: you can redistribute it and/or modify
%   it under the terms of the GNU General Public License 3.0
% DATE MODIFIED: April 02, 2026
% =========================================================================

function apply_custom_style(ax, fSize, fName, xtks, xmn, xmx)
    set(ax, 'FontSize', fSize, 'FontName', fName, 'LineWidth', 1, 'TickLabelInterpreter', 'tex');
    % 强制关闭 MATLAB 自动的科学计数法
    ax.YAxis.Exponent = 0; 
    try ax.YAxis.ExponentLabelsVisible = 'off'; catch; end % 兼容旧版本
    xlim([xmn, xmx]);
    xticks(xtks);
end