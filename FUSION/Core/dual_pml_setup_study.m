% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   dual_pml_setup_study.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Configures COMSOL 6.4's native arpacknonlinear eigenfrequency solver
%   for pure-emw / pure-ewfd dual-LD dispersive PML models.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [std1, sol1, e1] = dual_pml_setup_study(model, opts)
    if nargin < 2, opts = struct(); end
    neigs_def   = get_opt(opts, 'neigs',       20);
    shift_THz   = get_opt(opts, 'shift_THz',  500.0);
    rtol_def    = get_opt(opts, 'rtol',        1e-6);
    maxit_def   = get_opt(opts, 'maxeigit',   300);
    scaling_THz = get_opt(opts, 'scaling_THz', 100.0);
    expdeg_nep  = get_opt(opts, 'expdegnep',     4);

    std1 = model.study.create('std1');
    eig1 = std1.create('eig', 'Eigenfrequency');
    eig1.set('neigsactive', true);
    eig1.set('neigs', neigs_def);
    eig1.set('shiftactive', true);
    eig1.set('shift', format_shift_THz(shift_THz));
    eig1.set('eigwhich', 'lm');
    eig1.set('eigunit', 'THz');

    sol1 = model.sol.create('sol1');
    sol1.study('std1');
    sol1.attach('std1');
    sol1.create('st1', 'StudyStep');
    sol1.create('v1', 'Variables');
    e1 = sol1.create('e1', 'Eigenvalue');
    e1.set('control', 'user');
    e1.set('transform', 'eigenfrequency');
    e1.set('eigunit', 'THz');
    e1.set('eigsolver', 'arpacknonlinear');
    e1.set('neigs', neigs_def);
    e1.set('shift', format_shift_THz(shift_THz));
    e1.set('rtol', rtol_def);
    e1.set('maxeigit', maxit_def);
    e1.set('approxnep', 'fixed');
    e1.set('expdegnep', expdeg_nep);
    e1.set('scalingnep', 2*pi*scaling_THz*1e12);
    e1.set('qnrefinementnep', 'on');
    e1.set('qnmaxitnep', 25);
    e1.set('chkeigregion', 'off');
    e1.set('eigreschk', 'off');
    e1.set('eigsymchk', 'off');
    e1.set('eighermchk', 'off');
    e1.set('filtereigexpression', '');
    e1.set('storeeigsol', 'all');
    e1.set('maxnumberstoredeigsol', 1000);
    e1.feature('dDef').set('linsolver', 'mumps');
end

function s = format_shift_THz(val)
    if ischar(val) || isstring(val)
        s = char(val);
    else
        re = real(val); im = imag(val);
        if abs(im) < 1e-12
            s = sprintf('%.10g [THz]', re);
        elseif im >= 0
            s = sprintf('(%.10g+%.10g*j) [THz]', re, im);
        else
            s = sprintf('(%.10g-%.10g*j) [THz]', re, abs(im));
        end
    end
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
