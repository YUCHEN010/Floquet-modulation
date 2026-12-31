% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   compute_floquet_scattering.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Computes the five normalized harmonic scattering cross-sections
%   sigma_{sca,n} for n = {-2, -1, 0, +1, +2} from the Floquet excitation
%   and energy-exchange outputs (Eqs. (12)-(14) of PRE EX12592).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function sigma_cell = compute_floquet_scattering(Exc, Exchange, Params, as)
    nF = Params.n_floquet;
    sigma_cell = { ...
        -(Exchange.WJ(nF-1,:) + Exchange.WP(nF-1,:) + Exchange.Pabs(nF-1,:)) ./ as, ...
        -(Exchange.WJ(nF,:)   + Exchange.WP(nF,:)   + Exchange.Pabs(nF,:))   ./ as, ...
        (Exc.ext - Exchange.WJ(nF+1,:) - Exchange.WP(nF+1,:) - Exchange.Pabs(nF+1,:)) ./ as, ...
        -(Exchange.WJ(nF+2,:) + Exchange.WP(nF+2,:) + Exchange.Pabs(nF+2,:)) ./ as, ...
        -(Exchange.WJ(nF+3,:) + Exchange.WP(nF+3,:) + Exchange.Pabs(nF+3,:)) ./ as  ...
    };
end
