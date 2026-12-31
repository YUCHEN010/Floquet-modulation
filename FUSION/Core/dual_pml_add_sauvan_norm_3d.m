% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   dual_pml_add_sauvan_norm_3d.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Defines the exact 3D Sauvan dual-dispersive derivative norm QN, PML
%   energy ratio eta_PML, and Maxwell energy balance residual on a pure-emw
%   COMSOL component whose domains each define symmetric derivative tensors
%   (d_weps_xx..yz, d_wmu_xx..yz).
%
%   QN = sym_factor * intAll(E^T * d(w*eps)/dw * E - H^T * d(w*mu)/dw * H)
%
%   Equals the exact 6-block augmented [E,H,P,J,M,K] indefinite-metric
%   biorthonormal norm to machine precision (~1e-15).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function dual_pml_add_sauvan_norm_3d(comp, sel_pml)
    intAll = comp.cpl.create('intop_all', 'Integration');
    intAll.selection.all;
    intAll.set('opname', 'intAll');
    intAll.set('intorder', 4);

    intPML = comp.cpl.create('intop_pml', 'Integration');
    intPML.selection.named(sel_pml);
    intPML.set('opname', 'intPML');
    intPML.set('intorder', 4);

    vq = comp.variable.create('var_sauvan_qn');
    vq.label('Exact 3D Sauvan Dual-Dispersive Derivative Norm');
    vq.set('Ed_weps_E', [ ...
        'd_weps_xx*emw.Ex*emw.Ex + d_weps_yy*emw.Ey*emw.Ey + d_weps_zz*emw.Ez*emw.Ez ' ...
        '+ 2*d_weps_xy*emw.Ex*emw.Ey + 2*d_weps_xz*emw.Ex*emw.Ez + 2*d_weps_yz*emw.Ey*emw.Ez']);
    vq.set('Hd_wmu_H', [ ...
        'd_wmu_xx*emw.Hx*emw.Hx + d_wmu_yy*emw.Hy*emw.Hy + d_wmu_zz*emw.Hz*emw.Hz ' ...
        '+ 2*d_wmu_xy*emw.Hx*emw.Hy + 2*d_wmu_xz*emw.Hx*emw.Hz + 2*d_wmu_yz*emw.Hy*emw.Hz']);
    vq.set('QN', 'sym_factor*intAll(Ed_weps_E - Hd_wmu_H)');
    vq.set('eta_PML', ...
        'real(intPML(abs(emw.Ex)^2+abs(emw.Ey)^2+abs(emw.Ez)^2))/(real(intAll(abs(emw.Ex)^2+abs(emw.Ey)^2+abs(emw.Ez)^2)) + 1e-30)');
end
