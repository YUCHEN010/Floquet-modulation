% =========================================================================
% PROJECT:  FUSION — FLOQUET MODULATION (Revised v2.0)
% MODULE:   pair_negative_freq_QNMs.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Constructs exact zero-cost negative-frequency conjugate-twin QNMs from
%   a positive-frequency QNM basis via Maxwell reality symmetry:
%       omega_{-alpha} = -conj(omega_alpha),
%       Phi_{-alpha}(r) = conj(Phi_alpha(r))
%   (Appendix G.2, Eq. (28) of PRE EX12592).
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function QNM_paired = pair_negative_freq_QNMs(QNM, Target_Indices)
    if nargin < 2 || isempty(Target_Indices)
        Target_Indices = 1:numel(QNM.omega);
    end
    Target_Indices = Target_Indices(:).';

    QNM_paired = QNM;
    w_pos = reshape(QNM.omega(Target_Indices), [], 1);

    if any(real(w_pos) < 0)
        % Already contains negative-frequency modes; just slice cleanly
        QNM_paired.omega = w_pos;
        if isfield(QNM, 'eps'),    QNM_paired.eps    = reshape(QNM.eps(Target_Indices), [], 1); end
        if isfield(QNM, 'lambda'), QNM_paired.lambda = reshape(QNM.lambda(Target_Indices), [], 1); end
        flist = {'Ex','Ey','Ez','Hx','Hy','Hz','Px','Py','Pz','Jx','Jy','Jz'};
        for k = 1:numel(flist)
            f = flist{k};
            if isfield(QNM, f), QNM_paired.(f) = QNM.(f)(Target_Indices, :); end
        end
        return;
    end

    QNM_paired.omega = [w_pos; -conj(w_pos)];
    if isfield(QNM, 'eps')
        eps_pos = reshape(QNM.eps(Target_Indices), [], 1);
        QNM_paired.eps = [eps_pos; conj(eps_pos)];
    end
    if isfield(QNM, 'lambda')
        lam_pos = reshape(QNM.lambda(Target_Indices), [], 1);
        QNM_paired.lambda = [lam_pos; -conj(lam_pos)];
    end
    flist = {'Ex','Ey','Ez','Hx','Hy','Hz','Px','Py','Pz','Jx','Jy','Jz'};
    for k = 1:numel(flist)
        f = flist{k};
        if isfield(QNM, f)
            F_pos = QNM.(f)(Target_Indices, :);
            QNM_paired.(f) = [F_pos; conj(F_pos)];
        end
    end
    QNM_paired.n_pos_modes = numel(w_pos);
    QNM_paired.is_conjugate_paired = true;
end
