% =========================================================================
% PROJECT:  FUSION v3.0  (Benchmark: Ptitcyn et al. LPR 2023 Fig. 5e)
% MODULE:   analytical_static_Mie_3D.m
% -------------------------------------------------------------------------
% DESCRIPTION:
%   Exact analytical 3D static Mie scattering solver (Bohren & Huffman) for a
%   homogeneous dispersive sphere of radius R excited by an x-polarized plane
%   wave propagating along +z in MAN 8.3 exp(+i*omega*t) convention:
%       E_inc(r, w) = x_hat * exp(-i * k0 * z).
%   Used to independently validate static (Ms = 0) 3D QNM + 3D Free-Space
%   Dyadic Green's Function accuracy and Floquet_Mie_Lorentz_TD.m at Ms = 0.
%
% INPUT PARAMETERS:
%   omega_vec : [nw x 1] Angular frequencies [rad/s] (MAN 8.3 exp(+i*w*t)).
%   R         : [m]      Sphere radius.
%   eps_fun   : [handle] Relative permittivity function eps(omega) in exp(+i*w*t).
%   z_A       : [m]      Forward-axis E-probe coordinate A = (0, 0, z_A).
%   x_B       : [m]      Equatorial H-probe coordinate B = (x_B, 0, 0).
%   n_max     : [int]    Maximum spherical multipole order (default 12).
%
% OUTPUTS:
%   Ex_A      : [nw x 1] Exact static scattered Ex^sca(r_A, omega) [V/m].
%   Hy_B      : [nw x 1] Exact static scattered Hy^sca(r_B, omega) [A/m].
% =========================================================================

function [Ex_A, Hy_B] = analytical_static_Mie_3D(omega_vec, R, eps_fun, z_A, x_B, n_max)
    if nargin < 6
        n_max = 12;
    end
    eps0 = 8.854187817e-12;
    mu0  = 4*pi*1e-7;
    c0   = 1 / sqrt(eps0 * mu0);
    Z0   = sqrt(mu0 / eps0);

    omega_vec = omega_vec(:);
    nw = numel(omega_vec);
    Ex_A = zeros(nw, 1);
    Hy_B = zeros(nw, 1);

    % Note: Standard Bohren & Huffman uses exp(-i*w*t) (outgoing h_n^(1), inc exp(+i*k*z)).
    % We compute in standard Bohren & Huffman exp(-i*w*t) convention first, then take conj()
    % to convert directly to MAN 8.3's exp(+i*w*t) convention (inc exp(-i*k*z))!
    % Wait: check eps(w) convention!
    %   In exp(+i*w*t): eps_plus(w)  = 1 - wp^2 / (w^2 - w0^2 - i*g*w)  [Im < 0 for w > 0]
    %   In exp(-i*w*t): eps_minus(w) = conj(eps_plus(w)) = 1 - wp^2 / (w^2 - w0^2 + i*g*w) [Im > 0 for w > 0]

    for iw = 1:nw
        w = omega_vec(iw);
        if abs(w) < 1e-6, continue; end
        sgn = sign(real(w));
        if sgn == 0, sgn = 1; end
        w_pos = abs(w);

        k0 = w_pos / c0;
        eps_minus = conj(eps_fun(w_pos)); % exp(-i*w*t): Im(eps) > 0
        m  = sqrt(eps_minus);
        if imag(m) < 0, m = -m; end

        x  = k0 * R;
        mx = m * x;
        krA = k0 * z_A;
        krB = k0 * x_B;

        % Spherical Bessel j_n(z), h_n^(1)(z) and Riccati-Bessel derivatives psi_n'(z), xi_n'(z)
        n_vec = (1:n_max).';
        jx   = sph_bessel_j(n_vec, x);
        jmx  = sph_bessel_j(n_vec, mx);
        hx   = sph_hankel_1(n_vec, x);
        hA   = sph_hankel_1(n_vec, krA);
        hB   = sph_hankel_1(n_vec, krB);

        % Riccati-Bessel: psi_n(z) = z*j_n(z), xi_n(z) = z*h_n^(1)(z)
        % Derivative: psi_n'(z) = z*j_{n-1}(z) - n*j_n(z)
        jxm1  = [sin(x)/x;   jx(1:end-1)];
        jmxm1 = [sin(mx)/mx; jmx(1:end-1)];
        hxm1  = [-1i*exp(1i*x)/x;     hx(1:end-1)];
        hAm1  = [-1i*exp(1i*krA)/krA; hA(1:end-1)];
        hBm1  = [-1i*exp(1i*krB)/krB; hB(1:end-1)];

        psix   = x  .* jx;   dpsix  = x  .* jxm1  - n_vec .* jx;
        psimx  = mx .* jmx;  dpsimx = mx .* jmxm1 - n_vec .* jmx;
        xix    = x  .* hx;   dxix   = x  .* hxm1  - n_vec .* hx;

        % Bohren & Huffman Mie scattering coefficients a_n (TM/electric), b_n (TE/magnetic)
        an = (m .* psimx .* dpsix  - psix .* dpsimx) ./ (m .* psimx .* dxix  - xix .* dpsimx);
        bn = (psimx .* dpsix  - m .* psix .* dpsimx) ./ (psimx .* dxix  - m .* xix .* dpsimx);

        % Bohren & Huffman Eq. (4.45):
        %   E_sca = sum_n E_n * (i*a_n*N_{e1n}^(3) - b_n*M_{o1n}^(3)),  E_n = i^n * (2n+1) / (n(n+1))
        %   H_sca = (k/(w*mu0)) * sum_n E_n * (i*b_n*N_{o1n}^(3) + a_n*M_{e1n}^(3))
        En = (1i.^n_vec) .* (2*n_vec + 1) ./ (n_vec .* (n_vec + 1));

        % At Point A (0, 0, +z_A): theta = 0, phi = 0 => theta_hat = x_hat, phi_hat = y_hat
        % At theta = 0: pi_n(1) = tau_n(1) = n(n+1)/2
        %   M_{o1n}^(3) . x_hat = +h_n^(1)(krA) * pi_n(1)
        %   N_{e1n}^(3) . x_hat = +(1/krA)*[krA*h_n^(1)(krA)]' * tau_n(1)
        pi_0  = n_vec .* (n_vec + 1) / 2;
        tau_0 = pi_0;
        dxiA_over_krA = (krA .* hAm1 - n_vec .* hA) / krA;
        Ex_A_minus = sum(En .* (1i * an .* dxiA_over_krA .* tau_0 - bn .* hA .* pi_0));

        % At Point B (+x_B, 0, 0): theta = pi/2, phi = 0 => r_hat = x_hat, theta_hat = -z_hat, phi_hat = y_hat
        % We need H_sca . y_hat = H_sca . phi_hat!
        % From B&H (4.50):
        %   M_{e1n}^(3) . phi_hat = -sin(phi) * tau_n(0) * h_n^(1) = 0  (since phi = 0!)
        %   Wait: M_{e1n} has -cos(phi)*pi_n*theta_hat? Let's check B&H (4.50) carefully!
        %   B&H (4.50):
        %     M_{o1n} = +cos(phi)*pi_n*z_n * theta_hat - sin(phi)*tau_n*z_n * phi_hat
        %     M_{e1n} = -sin(phi)*pi_n*z_n * theta_hat - cos(phi)*tau_n*z_n * phi_hat
        %     N_{o1n} = sin(phi)*n(n+1)*sin(th)*pi_n*(z_n/kr)*r_hat + sin(phi)*tau_n*([kr*z_n]'/kr)*theta_hat + cos(phi)*pi_n*([kr*z_n]'/kr)*phi_hat
        %     N_{e1n} = cos(phi)*n(n+1)*sin(th)*pi_n*(z_n/kr)*r_hat + cos(phi)*tau_n*([kr*z_n]'/kr)*theta_hat - sin(phi)*pi_n*([kr*z_n]'/kr)*phi_hat
        %   At phi = 0, theta = pi/2 (cos(theta) = 0):
        %     M_{e1n} . phi_hat = -tau_n(0) * h_n^(1)(krB)
        %     N_{o1n} . phi_hat = +pi_n(0)  * ([krB*h_n^(1)(krB)]' / krB)
        %   Check B&H Eq. (4.45) sign of H_sca:
        %     H_sca = (k / (w*mu0)) * sum E_n * (i*b_n*N_{o1n}^(3) + a_n*M_{e1n}^(3))
        %     Check far-field (krB >> 1) for electric dipole (n=1, a1 only):
        %       pi_1(0) = 1, tau_1(0) = 0!
        %       Wait: at x-axis (phi=0, theta=pi/2), an x-directed electric dipole has ZERO radiation along x!
        %       YES!! Because p || x_hat and r_B || x_hat, r_hat x p = 0! So ED (a1, tau_1(0)=0) gives ZERO at B!
        %       What about MD (b1, y-directed magnetic dipole m || y_hat)?
        %       N_{o11} . phi_hat = +pi_1(0) * dxiB/krB = +1 * (-i * e^{ikr}/kr * ...)?
        %       Let's verify: H_inc = (1/Z0)*y_hat*e^{ikz}, at theta=pi/2, phi=0:
        %       E_n(1) = i * 3/2. i*b1 * E_1 * (+1) * dxiB/krB.
        %       Let's also check H_inc(0) expansion using B&H (4.40) to be 1000% sure of sign!
        %       B&H (4.40): H_inc = -(k/(w*mu0)) * sum E_n * (M_{e1n}^(1) + i*N_{o1n}^(1))
        %       Check at r -> 0 (only n=1 contributes):
        %         j_1(kr) ~ kr/3, [kr*j_1]'/kr ~ 2/3, pi_1(0) = 1, tau_1(0) = 0
        %         -(1/Z0) * (i*3/2) * (i * 1 * 2/3) = -(1/Z0) * (-1) = +1/Z0 * y_hat! EXACT!
        %       And B&H (4.45): H_sca = (k/(w*mu0)) * sum E_n * (i*b_n*N_{o1n}^(3) + a_n*M_{e1n}^(3))!
        [pi_90, tau_90] = mie_pi_tau(n_max, 0.0);
        dxiB_over_krB = (krB .* hBm1 - n_vec .* hB) / krB;
        Hy_B_minus = (1 / Z0) * sum(En .* (1i * bn .* dxiB_over_krB .* pi_90 - an .* hB .* tau_90));

        % Convert exp(-i*w*t) -> MAN 8.3 exp(+i*w*t):
        % For w > 0: X_plus(+w) = conj(X_minus(+w)). For w < 0: X_plus(-w) = conj(X_plus(+w)) = X_minus(+w)!
        if sgn > 0
            Ex_A(iw) = conj(Ex_A_minus);
            Hy_B(iw) = conj(Hy_B_minus);
        else
            Ex_A(iw) = Ex_A_minus;
            Hy_B(iw) = Hy_B_minus;
        end
    end
end

function j = sph_bessel_j(n, z)
    j = sqrt(pi ./ (2 * z)) .* besselj(n + 0.5, z);
end

function h = sph_hankel_1(n, z)
    h = sqrt(pi ./ (2 * z)) .* besselh(n + 0.5, 1, z);
end

function [pi_n, tau_n] = mie_pi_tau(n_max, mu)
    pi_n  = zeros(n_max, 1);
    tau_n = zeros(n_max, 1);
    pi_n(1) = 1;
    if n_max >= 2
        pi_n(2) = 3 * mu;
    end
    for n = 3:n_max
        pi_n(n) = ((2*n - 1)*mu*pi_n(n-1) - n*pi_n(n-2)) / (n - 1);
    end
    for n = 1:n_max
        if n == 1
            pi_prev = 0;
        else
            pi_prev = pi_n(n - 1);
        end
        tau_n(n) = n * mu * pi_n(n) - (n + 1) * pi_prev;
    end
end
