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




% =========================================================================
% QNM 广义归一化积分计算 (基于 P 和 J 辅助场)
% 公式: <psi|D|psi> = Integral( eps_inf*E^2 - mu0*H^2 + coeff_P*P^2 - coeff_J*J^2 )
% =========================================================================

% 3. 初始化归一化结果数组
n_modes = length(QNM.omega);
Norm_Values = zeros(n_modes, 1);
 epsilon0 = 8.854187817e-12;
fprintf('开始计算 QNM 归一化积分...\n');

for k = 1:3
    k2=k;
    % --- (1) 电场项: epsilon_inf * E * E ---
    % 注意：不取共轭 (E dot E)
    E_dot_E = QNM.Ex(k,:).*QNM.Ex(k2,:)+ QNM.Ey(k,:).* QNM.Ey(k2,:);
    if isfield(QNM, 'Ez'), E_dot_E = E_dot_E + QNM.Ez(k,:).*QNM.Ez(k2,:); end
    
    Term_E = QNM.D_1.* E_dot_E;
    
    % --- (2) 磁场项: -mu0 * H * H ---
    H_dot_H = QNM.Hx(k,:).*QNM.Hx(k2,:) + QNM.Hy(k,:).*QNM.Hy(k2,:);
    if isfield(QNM, 'Hz'), H_dot_H = H_dot_H + QNM.Hz(k,:).*QNM.Hz(k2,:); end
    
    Term_H = QNM.D_2 .* H_dot_H;
    
    % --- (3) 极化场项: + omega0^2 / (eps_inf * wp^2) * P * P ---
    % 仅在金属区域计算
    P_dot_P = QNM.Px(k,:).*QNM.Px(k2,:)+ QNM.Py(k,:).*QNM.Py(k2,:);
    if isfield(QNM, 'Pz'), P_dot_P = P_dot_P + QNM.Pz(k,:).*QNM.Pz(k2,:);end
        
    Term_P = QNM.D_3 .* P_dot_P;
   
    
    % --- (4) 电流场项: - 1 / (eps_inf * wp^2) * J * J
    J_dot_J = QNM.Jx(k,:).*QNM.Jx(k2,:) + QNM.Jy(k,:).*QNM.Jy(k2,:);
    if isfield(QNM, 'Jz'), J_dot_J = J_dot_J + QNM.Jz(k,:).*QNM.Jz(k2,:);end
        
    Term_J = QNM.D_4.* J_dot_J;

  
   
    
    % --- (5) 总积分 ---
    % 被积函数密度 (J/m^3 或类似量纲)
    Integrand = Term_E + Term_H + Term_P + Term_J;
    
    % 体积积分 sum( f * dV )
    Norm_Values(k) = Integrand * transpose(QNM.mesh_vol);
    
    fprintf('Mode %d Norm Value: %+.14f %+.14fi\n', k, real(Norm_Values(k)),imag(Norm_Values(k)));
end

% 如果需要将模态场归一化（使得积分为 1）：
% Normalize_Factor = sqrt(Norm_Values);
% QNM.Ex = QNM.Ex ./ Normalize_Factor.';
% ... (对所有场分量 P, J, H 执行同样操作)

















% =========================================================================
% QNM 广义归一化积分计算 (基于 P 和 J 辅助场)
% 公式: <psi|D|psi> = Integral( eps_inf*E^2 - mu0*H^2 + coeff_P*P^2 - coeff_J*J^2 )
% =========================================================================

% 3. 初始化归一化结果数组
n_modes = length(QNM.omega);
Norm_Values = zeros(n_modes, 1);
 epsilon0 = 8.854187817e-12;
fprintf('开始计算 QNM 归一化积分...\n');

for k = 1:n_modes
    % --- (1) 电场项: epsilon_inf * E * E ---
    % 注意：不取共轭 (E dot E)
    E_dot_E = QNM.Ex(k,:).^2 + QNM.Ey(k,:).^2;
    if isfield(QNM, 'Ez'), E_dot_E = E_dot_E + QNM.Ez(k,:).^2; end
    
    % Term_E = (QNM.D_1+epsilon0*QNM.epsilon_1.*QNM.omegap_1.^2./QNM.omega(k)^2).* E_dot_E;
    Term_E = QNM.D_1.* E_dot_E;
    % --- (2) 磁场项: -mu0 * H * H ---
    H_dot_H = QNM.Hx(k,:).^2 + QNM.Hy(k,:).^2;
    if isfield(QNM, 'Hz'), H_dot_H = H_dot_H + QNM.Hz(k,:).^2; end
    
    Term_H = QNM.D_2 .* H_dot_H;
    
    % --- (3) 极化场项: + omega0^2 / (eps_inf * wp^2) * P * P ---
    % 仅在金属区域计算
    P_dot_P = QNM.Px(k,:).^2 + QNM.Py(k,:).^2;
    if isfield(QNM, 'Pz'), P_dot_P = P_dot_P + QNM.Pz(k,:).^2;end
        
    Term_P = QNM.D_3 .* P_dot_P;
   
    
    % --- (4) 电流场项: - 1 / (eps_inf * wp^2) * J * J
    J_dot_J = QNM.Jx(k,:).^2 + QNM.Jy(k,:).^2;
    if isfield(QNM, 'Jz'), J_dot_J = J_dot_J + QNM.Jz(k,:).^2;end
        
    Term_J = QNM.D_4.* J_dot_J;

  
   
    
    % --- (5) 总积分 ---
    % 被积函数密度 (J/m^3 或类似量纲)
    Integrand = Term_E + Term_H + Term_P + Term_J;
    
    % 体积积分 sum( f * dV )
    Norm_Values(k) = Integrand * transpose(QNM.mesh_vol);
    
    fprintf('Mode %d Norm Value: %+.14f %+.14fi\n', k, real(Norm_Values(k)),imag(Norm_Values(k)));
end

% 如果需要将模态场归一化（使得积分为 1）：
% Normalize_Factor = sqrt(Norm_Values);
% QNM.Ex = QNM.Ex ./ Normalize_Factor.';
% ... (对所有场分量 P, J, H 执行同样操作)