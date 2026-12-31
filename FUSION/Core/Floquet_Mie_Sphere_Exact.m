function [sig_bands, band_orders] = Floquet_Mie_Sphere_Exact(omegav, omega_p_tot, gamma_Ag, eps_inf, r0, Omega, Mp, nn, nu_max)
% FLOQUET_MIE_SPHERE_EXACT: Converged analytical Floquet-Mie solver for a
% time-modulated Drude sphere: eps(w,t) = eps_inf - omega_p_tot^2*(1+Mp*cos(Omega*t))/(w^2 + i*gamma*w).
%
% Returns normalized scattering cross-sections sigma_sca / (pi*r0^2) for harmonics
% band_orders = [-2, -1, 0, +1, +2] corresponding to [w-2*Omega, w-Omega, w, w+Omega, w+2*Omega].
%
% NOTE on truncation order nn:
%   Must satisfy nn >> beta = 0.25 * Mp * omega_res / Omega.
%   For SFig2 (Mp=0.05, Omega=0.005e15, omega_EQ=0.463*wp): beta_EQ = 15.88,
%   so SFig2.nb's original nn=12 is under-truncated (4.2% ripples in the EQ valley),
%   while nn >= 30 (default nn=35) is converged to < 1e-6!

    if nargin < 8 || isempty(nn),     nn = 35; end
    if nargin < 9 || isempty(nu_max), nu_max = 4; end

    eps0 = 8.854187817e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 1 / sqrt(eps0 * mu0);
    as   = pi * r0^2;

    Nw = numel(omegav);
    j_rng = (-nn:nn).';
    Nb = numel(j_rng);

    sbj  = @(n, z) sqrt(pi ./ (2*z)) .* besselj(n + 0.5, z);
    sbh1 = @(n, z) sqrt(pi ./ (2*z)) .* besselh(n + 0.5, 1, z);

    Mmod = eye(Nb) + (Mp/2) * (diag(ones(Nb-1, 1), 1) + diag(ones(Nb-1, 1), -1));
    inc_v = zeros(Nb, 1);
    inc_v(nn + 1) = 1;

    % j_rng = -nn:nn with w_j = w - j*Omega:
    %   j = +2 -> w - 2*Omega (index nn + 3)
    %   j = +1 -> w -   Omega (index nn + 2)
    %   j =  0 -> w           (index nn + 1)
    %   j = -1 -> w +   Omega (index nn)
    %   j = -2 -> w + 2*Omega (index nn - 1)
    band_orders = [-2, -1, 0, 1, 2];
    idx5 = [nn + 3, nn + 2, nn + 1, nn, nn - 1];
    sig_bands = zeros(5, Nw);

    for iw = 1:Nw
        wj = omegav(iw) - j_rng * Omega;
        k0 = wj / c0;
        chi_j = -(omega_p_tot^2) ./ (wj.^2 + 1i * gamma_Ag * wj);
        [Seig, D2] = eig(diag(k0.^2) * (eps_inf * eye(Nb) + diag(chi_j) * Mmod));
        kap = sqrt(diag(D2));
        kap(imag(kap) < 0) = -kap(imag(kap) < 0);

        for nu = 1:nu_max
            xj = k0 * r0;
            ki = kap * r0;
            zM1x = sbj(nu, xj);  zN1x = sbj(nu - 1, xj) - (nu ./ xj) .* zM1x;
            zM3x = sbh1(nu, xj); zN3x = sbh1(nu - 1, xj) - (nu ./ xj) .* zM3x;
            zM1k = sbj(nu, ki);  zN1k = sbj(nu - 1, ki) - (nu ./ ki) .* zM1k;

            ci = max(abs(zM1k), abs(zN1k)); ci(ci == 0) = 1;
            cs = max(abs(zM3x), abs(zN3x)); cs(cs == 0) = 1;

            AM = [Seig * diag(zM1k ./ ci), -diag(zM3x ./ cs); ...
                  diag(1 ./ k0) * Seig * diag((kap .* zN1k) ./ ci), -diag(zN3x ./ cs)];
            AN = [Seig * diag(zN1k ./ ci), -diag(zN3x ./ cs); ...
                  diag(1 ./ k0) * Seig * diag((kap .* zM1k) ./ ci), -diag(zM3x ./ cs)];

            sM = AM \ [zM1x .* inc_v; zN1x .* inc_v];
            sN = AN \ [zN1x .* inc_v; zM1x .* inc_v];
            bn = -(sM(Nb + 1 : end) ./ cs);
            an = -(sN(Nb + 1 : end) ./ cs);

            sig_bands(:, iw) = sig_bands(:, iw) + ...
                (2*pi ./ (k0(idx5).^2)) * (2*nu + 1) .* (abs(an(idx5)).^2 + abs(bn(idx5)).^2) / as;
        end
    end
end
