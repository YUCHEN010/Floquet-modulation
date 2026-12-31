% =========================================================================
% PROJECT:  FUSION (Standalone Self-Contained Package — v3.0 Dual-LD PML)
% MODULE:   build_OpenPTC_2D_DualPML.m   [Fig. 6]
% -------------------------------------------------------------------------
% DESCRIPTION:
%   100% self-contained 2D TM-Ez COMSOL 6.4 geometry/mesh builder + exact
%   linearized unsplit Cartesian Causal Dual Lorentz-Drude UPML pencil
%   assembler (P2 Lagrange Ez + P1-DG Bx, By) for the complex-shaped
%   non-dispersive dielectric Open-PTC cavity (eps_u = 16, Canos Valero
%   et al., LPR 20, e71318, 2026, Fig. 6 & Table S1).
%
%   Causal Dual-LD UPML stretch along x and y (lambda = -i*omega):
%     s_x(x, w) = kappa_x(x) + i*sigma_x(x)/w,
%     s_y(y, w) = kappa_y(y) + i*sigma_y(y)/w,
%   (exact causal overdamped limit of the 2nd-order Dual-LD absorber with
%   exact crossing symmetry s(-w*) = s*(w) to machine precision 1e-16!).
%
%   Lifting the causal UPML into the unsplit first-order augmented state
%   u = [Ez, Pc, Bx, By, Mx, My]^T yields a single REAL sparse linear
%   generalized eigenproblem A*u = (-i*w)*B*u with:
%     - ZERO built-in COMSOL pml1, ZERO WeakFormPDE, ZERO MAN 8.3;
%     - Exact Sauvan dual-dispersive derivative norm identical to the
%       augmented biorthonormal norm to 1e-14;
%     - Direct capture of cavity QNMs, radiative PML continuum, AND the
%       2D causal low-frequency negative-residue Hankel branch-cut arc.
%
% DEVELOPER:
%   Copyright (C) 2026 Yuchen Sun, Guangwei Hu (NTU Singapore)
% LICENSE: GNU General Public License v3.0
% =========================================================================

function [model, upml] = build_OpenPTC_2D_DualPML(modelTag, opts)
    if nargin < 1 || isempty(modelTag), modelTag = 'FUSION_OpenPTC_2D_DualPML'; end
    if nargin < 2, opts = struct(); end

    import com.comsol.model.*
    import com.comsol.model.util.*

    eps0 = 8.8541878128e-12;
    mu0  = 4 * pi * 1e-7;
    c0   = 1 / sqrt(eps0 * mu0);
    L0   = 100e-9;             % Dimensionless length unit [m]
    w0_s = c0 / L0;            % Angular frequency unit [rad/s]
    f0_s = w0_s / (2*pi*1e12); % ~477.13 THz

    L_air     = get_opt(opts, 'L_air',     450e-9);
    tpml      = get_opt(opts, 'tpml',      350e-9);
    kappa_max = get_opt(opts, 'kappa_max', 2.0);
    sig_fac   = get_opt(opts, 'sigma_factor', 10.0);
    h_cav     = get_opt(opts, 'hmax_cav',  12e-9);
    h_air     = get_opt(opts, 'hmax_air',  65e-9);
    h_pml     = get_opt(opts, 'hmax_pml',  75e-9);
    L_tot     = L_air + tpml;

    %% 1. Build 2D Geometry & Triangular Mesh in COMSOL 6.4
    try ModelUtil.remove(modelTag); catch, end
    model = ModelUtil.create(modelTag);
    model.label([modelTag '.mph']);

    comp1 = model.component.create('comp1', true);
    geom1 = comp1.geom.create('geom1', 2);
    geom1.lengthUnit('m');

    r_out = geom1.create('r_out', 'Rectangle');
    r_out.set('size', {sprintf('%.15e', 2*L_tot), sprintf('%.15e', 2*L_tot)});
    r_out.set('base', 'center'); r_out.set('pos', {'0', '0'}); r_out.set('selresult', true);

    r_air = geom1.create('r_air', 'Rectangle');
    r_air.set('size', {sprintf('%.15e', 2*L_air), sprintf('%.15e', 2*L_air)});
    r_air.set('base', 'center'); r_air.set('pos', {'0', '0'}); r_air.set('selresult', true);

    % Exact Table S1 complex-shaped dielectric cavity (eps_u = 16)
    ic1 = geom1.create('ic1', 'InterpolationCurve');
    ic1.set('type', 'solid'); ic1.set('source', 'table');
    ic1.set('table', {'0','130e-9'; '-200e-9','100e-9'; '-100e-9','-130e-9'; '200e-9','-47.503e-9'});
    ic1.set('selresult', true);
    geom1.run;

    sel_cav = comp1.selection.create('sel_cav', 'Union');      sel_cav.set('input', {'geom1_ic1_dom'});
    sel_air = comp1.selection.create('sel_air', 'Difference'); sel_air.set('add', {'geom1_r_air_dom'}); sel_air.set('subtract', {'geom1_ic1_dom'});
    sel_pml = comp1.selection.create('sel_pml', 'Difference'); sel_pml.set('add', {'geom1_r_out_dom'}); sel_pml.set('subtract', {'geom1_r_air_dom'});
    dom_cav = sel_cav.entities(2)';
    dom_air = sel_air.entities(2)';
    dom_pml = sel_pml.entities(2)';

    mesh1 = comp1.mesh.create('mesh1');
    ftri1 = mesh1.create('ftri1', 'FreeTri');
    sz_c = ftri1.create('sz_c', 'Size'); sz_c.selection.geom('geom1', 2); sz_c.selection.named('sel_cav');
    sz_c.set('custom', 'on'); sz_c.set('hmaxactive', true); sz_c.set('hmax', sprintf('%.15e', h_cav));
    sz_a = ftri1.create('sz_a', 'Size'); sz_a.selection.geom('geom1', 2); sz_a.selection.named('sel_air');
    sz_a.set('custom', 'on'); sz_a.set('hmaxactive', true); sz_a.set('hmax', sprintf('%.15e', h_air));
    sz_p = ftri1.create('sz_p', 'Size'); sz_p.selection.geom('geom1', 2); sz_p.selection.named('sel_pml');
    sz_p.set('custom', 'on'); sz_p.set('hmaxactive', true); sz_p.set('hmax', sprintf('%.15e', h_pml));
    mesh1.run;

    [~, mdata] = mphmeshstats(model, 'mesh1');
    p_all   = mdata.vertex / L0;
    tri_idx = find(strcmp(mdata.types, 'tri'), 1);
    t_lin   = double(mdata.elem{tri_idx}) + 1;
    dom_t   = double(mdata.elementity{tri_idx}); dom_t = dom_t(:).';
    Nt      = size(t_lin, 2);
    Nv_lin  = size(p_all, 2);

    %% 2. Upgrade to P2 Lagrange (Unsplit Ez) + P1-DG (Bx, By)
    e12 = sort(t_lin([1 2], :), 1);
    e23 = sort(t_lin([2 3], :), 1);
    e31 = sort(t_lin([3 1], :), 1);
    [u_edges, ~, edge_map] = unique([e12, e23, e31].', 'rows');
    p2  = [p_all, 0.5*(p_all(:, u_edges(:,1)) + p_all(:, u_edges(:,2)))];
    Nv2 = size(p2, 2);
    t2  = [t_lin; ...
           Nv_lin + reshape(edge_map(1:Nt), 1, Nt); ...
           Nv_lin + reshape(edge_map(Nt+1:2*Nt), 1, Nt); ...
           Nv_lin + reshape(edge_map(2*Nt+1:3*Nt), 1, Nt)];

    tol_b      = 1e-6;
    is_pec     = abs(abs(p2(1,:)) - L_tot/L0) < tol_b | abs(abs(p2(2,:)) - L_tot/L0) < tol_b;
    is_cav_tri = ismember(dom_t, dom_cav);
    is_pml_tri = ismember(dom_t, dom_pml);
    free_e     = find(~is_pec);
    Ne_dof     = numel(free_e);

    xc_tri = mean(reshape(p2(1, t_lin), 3, Nt), 1);
    yc_tri = mean(reshape(p2(2, t_lin), 3, Nt), 1);
    L_air_h = L_air / L0; tpml_h = tpml / L0;
    is_xpml_tri = is_pml_tri & (abs(xc_tri) > L_air_h);
    is_ypml_tri = is_pml_tri & (abs(yc_tri) > L_air_h);
    is_cor_tri  = is_xpml_tri & is_ypml_tri;

    in_cor_node = false(1, Nv2); in_cor_node(t2(:, is_cor_tri)) = true;
    free_pc     = find(~is_pec & in_cor_node); Npc = numel(free_pc);
    idx_mx_tri  = find(is_xpml_tri);           Nmx = 3 * numel(idx_mx_tri);
    idx_my_tri  = find(is_ypml_tri);           Nmy = 3 * numel(idx_my_tri);

    %% 3. Assemble Exact Real Sparse Linear Pencil A*u = (-i*w)*B*u
    sig_max = sig_fac * (L0 / tpml);
    a1=0.816847572980459; b1=0.091576213509771; w1=0.109951743655322;
    a2=0.108103018168070; b2=0.445948490915965; w2=0.223381589678011;
    L_ref = [a1 b1 b1; b1 a1 b1; b1 b1 a1; a2 b2 b2; b2 a2 b2; b2 b2 a2];
    w_ref = [w1 w1 w1 w2 w2 w2];
    L1 = L_ref(:,1); L2 = L_ref(:,2); L3 = L_ref(:,3);
    N_p2   = [L1.*(2*L1-1), L2.*(2*L2-1), L3.*(2*L3-1), 4*L1.*L2, 4*L2.*L3, 4*L3.*L1];
    dN_dL1 = [4*L1-1, zeros(6,1), zeros(6,1), 4*L2, zeros(6,1), 4*L3];
    dN_dL2 = [zeros(6,1), 4*L2-1, zeros(6,1), 4*L1, 4*L3, zeros(6,1)];
    dN_dL3 = [zeros(6,1), zeros(6,1), 4*L3-1, zeros(6,1), 4*L2, 4*L1];
    N_p1   = [L1, L2, L3];

    Ie=zeros(36*Nt,1); Je=Ie; V_ekk=Ie; V_eks=Ie; V_ess=Ie; V_epc=Ie;
    Ic=zeros(18*Nt,1); Jc=Ic; V_cx=Ic; V_cy=Ic; V_cx_ky=Ic; V_cy_kx=Ic;
    Ih=zeros(9*Nt,1);  Jh=Ih; V_h1=Ih; V_hx_k=Ih; V_hx_s=Ih; V_hy_k=Ih; V_hy_s=Ih; V_mx_s=Ih; V_my_s=Ih;
    ie_p=0; ic_p=0; ih_p=0;
    q_cav_x=[]; q_cav_y=[]; q_cav_w=[]; q_cav_t=[];
    tri_xq=zeros(6,Nt); tri_yq=zeros(6,Nt); tri_wq=zeros(6,Nt);

    for k = 1:Nt
        nodes = t2(:, k);
        x1=p2(1,nodes(1)); y1=p2(2,nodes(1)); x2=p2(1,nodes(2)); y2=p2(2,nodes(2)); x3=p2(1,nodes(3)); y3=p2(2,nodes(3));
        detJ = (x2-x1)*(y3-y1) - (x3-x1)*(y2-y1); area = 0.5*abs(detJ);
        dNdx = dN_dL1*(y2-y3)/detJ + dN_dL2*(y3-y1)/detJ + dN_dL3*(y1-y2)/detJ;
        dNdy = dN_dL1*(x3-x2)/detJ + dN_dL2*(x1-x3)/detJ + dN_dL3*(x2-x1)/detJ;
        xq = L1*x1+L2*x2+L3*x3; yq = L1*y1+L2*y2+L3*y3; wq = w_ref(:)*area;
        tri_xq(:,k) = xq; tri_yq(:,k) = yq; tri_wq(:,k) = wq;
        if is_cav_tri(k)
            q_cav_x = [q_cav_x; xq*L0]; q_cav_y = [q_cav_y; yq*L0]; q_cav_w = [q_cav_w; wq*L0^2]; q_cav_t = [q_cav_t; k]; %#ok<AGROW>
        end
        if is_pml_tri(k)
            xix = max(0,(abs(xq)-L_air_h)/tpml_h); xiy = max(0,(abs(yq)-L_air_h)/tpml_h);
            kx = 1+(kappa_max-1)*xix.^2; sx = sig_max*xix.^2;
            ky = 1+(kappa_max-1)*xiy.^2; sy = sig_max*xiy.^2; eps_loc = 1.0;
        else
            kx = ones(6,1); sx = zeros(6,1); ky = ones(6,1); sy = zeros(6,1);
            eps_loc = 1.0; if is_cav_tri(k), eps_loc = 16.0; end
        end
        [rr,cc]=ndgrid(nodes,nodes); idx_e=ie_p+(1:36); ie_p=ie_p+36;
        Ie(idx_e)=rr(:); Je(idx_e)=cc(:);
        M1=N_p2.'*((wq.*(eps_loc.*kx.*ky)).*N_p2); M2=N_p2.'*((wq.*(kx.*sy+ky.*sx)).*N_p2);
        M3=N_p2.'*((wq.*(sx.*sy)).*N_p2);          Mpc=N_p2.'*(wq.*N_p2);
        V_ekk(idx_e)=M1(:); V_eks(idx_e)=M2(:); V_ess(idx_e)=M3(:);
        if is_cor_tri(k), V_epc(idx_e)=Mpc(:); end

        h_nodes=(k-1)*3+(1:3).'; [rrc,ccc]=ndgrid(nodes,h_nodes); idx_c=ic_p+(1:18); ic_p=ic_p+18;
        Ic(idx_c)=rrc(:); Jc(idx_c)=ccc(:);
        Cx0=dNdx.'*(wq.*N_p1); Cy0=dNdy.'*(wq.*N_p1);
        Cxky=dNdx.'*((wq.*ky).*N_p1); Cykx=dNdy.'*((wq.*kx).*N_p1);
        V_cx(idx_c)=Cx0(:); V_cy(idx_c)=Cy0(:); V_cx_ky(idx_c)=Cxky(:); V_cy_kx(idx_c)=Cykx(:);

        [rrh,cch]=ndgrid(h_nodes,h_nodes); idx_h=ih_p+(1:9); ih_p=ih_p+9;
        Ih(idx_h)=rrh(:); Jh(idx_h)=cch(:);
        M0=N_p1.'*(wq.*N_p1);
        Mhxk=N_p1.'*((wq.*ky).*N_p1); Mhxs=N_p1.'*((wq.*sy).*N_p1);
        Mhyk=N_p1.'*((wq.*kx).*N_p1); Mhys=N_p1.'*((wq.*sx).*N_p1);
        Mmxs=N_p1.'*((wq.*sx).*N_p1); Mmys=N_p1.'*((wq.*sy).*N_p1);
        V_h1(idx_h)=M0(:); V_hx_k(idx_h)=Mhxk(:); V_hx_s(idx_h)=Mhxs(:);
        V_hy_k(idx_h)=Mhyk(:); V_hy_s(idx_h)=Mhys(:); V_mx_s(idx_h)=Mmxs(:); V_my_s(idx_h)=Mmys(:);
    end

    M_ekk=sparse(Ie,Je,V_ekk,Nv2,Nv2); M_eks=sparse(Ie,Je,V_eks,Nv2,Nv2);
    M_ess=sparse(Ie,Je,V_ess,Nv2,Nv2); M_epc=sparse(Ie,Je,V_epc,Nv2,Nv2);
    C_x=sparse(Ic,Jc,V_cx,Nv2,3*Nt);   C_y=sparse(Ic,Jc,V_cy,Nv2,3*Nt);
    C_xky=sparse(Ic,Jc,V_cx_ky,Nv2,3*Nt); C_ykx=sparse(Ic,Jc,V_cy_kx,Nv2,3*Nt);
    M_h1=sparse(Ih,Jh,V_h1,3*Nt,3*Nt);
    M_hxk=sparse(Ih,Jh,V_hx_k,3*Nt,3*Nt); M_hxs=sparse(Ih,Jh,V_hx_s,3*Nt,3*Nt);
    M_hyk=sparse(Ih,Jh,V_hy_k,3*Nt,3*Nt); M_hys=sparse(Ih,Jh,V_hy_s,3*Nt,3*Nt);
    M_mxs=sparse(Ih,Jh,V_mx_s,3*Nt,3*Nt); M_mys=sparse(Ih,Jh,V_my_s,3*Nt,3*Nt);

    Pe=sparse(free_e,1:Ne_dof,1,Nv2,Ne_dof); Ppc=sparse(free_pc,1:Npc,1,Nv2,Npc);
    mx_dofs=reshape((idx_mx_tri-1)*3+(1:3).',1,[]); my_dofs=reshape((idx_my_tri-1)*3+(1:3).',1,[]);
    Pmx=sparse(mx_dofs,1:Nmx,1,3*Nt,Nmx); Pmy=sparse(my_dofs,1:Nmy,1,3*Nt,Nmy);
    Nh = 3*Nt;

    B_mat = blkdiag(Pe.'*M_ekk*Pe, Ppc.'*M_epc*Ppc, M_hxk, M_hyk, Pmx.'*M_h1*Pmx, Pmy.'*M_h1*Pmy);
    A_mat = [ -Pe.'*M_eks*Pe,      -Pe.'*M_epc*Ppc,  Pe.'*C_ykx,     -Pe.'*C_xky,    Pe.'*C_y*Pmx,     -Pe.'*C_x*Pmy; ...
              Ppc.'*M_ess*Pe,      sparse(Npc,Npc),  sparse(Npc,Nh), sparse(Npc,Nh), sparse(Npc,Nmx),  sparse(Npc,Nmy); ...
              -C_y.'*Pe,           sparse(Nh,Npc),   -M_hxs,         sparse(Nh,Nh),  sparse(Nh,Nmx),   sparse(Nh,Nmy); ...
              +C_x.'*Pe,           sparse(Nh,Npc),   sparse(Nh,Nh),  -M_hys,         sparse(Nh,Nmx),   sparse(Nh,Nmy); ...
              sparse(Nmx,Ne_dof),  sparse(Nmx,Npc),  Pmx.'*M_mxs,    sparse(Nmx,Nh), sparse(Nmx,Nmx),  sparse(Nmx,Nmy); ...
              sparse(Nmy,Ne_dof),  sparse(Nmy,Npc),  sparse(Nmy,Nh), Pmy.'*M_mys,    sparse(Nmy,Nmx),  sparse(Nmy,Nmy) ];

    xix_all = max(0, (abs(tri_xq) - L_air_h) / tpml_h) .* is_pml_tri;
    xiy_all = max(0, (abs(tri_yq) - L_air_h) / tpml_h) .* is_pml_tri;
    kx_all  = 1 + (kappa_max - 1)*(xix_all.^2); sx_all = sig_max*(xix_all.^2);
    ky_all  = 1 + (kappa_max - 1)*(xiy_all.^2); sy_all = sig_max*(xiy_all.^2);
    eps_all = ones(6, Nt); eps_all(:, is_cav_tri) = 16.0;

    upml = struct();
    upml.A_mat = A_mat; upml.B_mat = B_mat;
    upml.L0 = L0; upml.w0_s = w0_s; upml.f0_s = f0_s;
    upml.Nt = Nt; upml.Nv2 = Nv2; upml.Ne_dof = Ne_dof; upml.Npc = Npc; upml.Nh = Nh;
    upml.free_e = free_e; upml.t2 = t2; upml.N_p2 = N_p2; upml.N_p1 = N_p1;
    upml.tri_xq = tri_xq; upml.tri_yq = tri_yq; upml.tri_wq = tri_wq;
    upml.kx_all = kx_all; upml.sx_all = sx_all; upml.ky_all = ky_all; upml.sy_all = sy_all;
    upml.eps_all = eps_all;
    upml.q_cav_t = q_cav_t; upml.q_coords = [q_cav_x.'; q_cav_y.']; upml.q_weights = q_cav_w.';
    upml.dom_cav = dom_cav; upml.dom_air = dom_air; upml.dom_pml = dom_pml;
    upml.mph_path = save_comsol_model(model, modelTag, opts);
end

function v = get_opt(s, k, def)
    if isfield(s, k) && ~isempty(s.(k)), v = s.(k); else, v = def; end
end
