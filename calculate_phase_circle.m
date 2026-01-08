function [output, dynamic_ref] = calculate_phase_circle(Sn, Sp, Sm, q, HampelWin, HampelStd, SmoothWin, return_type)
    if nargin < 8, return_type = 'phase'; end
    
    % 1. 计算原始残差信号 (Raw Residual)
    dynamic_ref_raw = Sn - q .* Sp;

    % [新增步骤] 对 dynamic_ref_raw 进行圆拟合并减去圆心 (去静态分量)
    % ==========================================================
    
    % 提取实部和虚部，并强制转换为列向量以确保矩阵运算正确
    x_data = real(dynamic_ref_raw(:));
    y_data = imag(dynamic_ref_raw(:));
    
    % Kasa 圆拟合算法实现
    x_m = mean(x_data);
    y_m = mean(y_data);
    u = x_data - x_m;
    v = y_data - y_m;
    
    Suu = sum(u.^2); 
    Svv = sum(v.^2); 
    Suv = sum(u.*v);
    Suuu = sum(u.^3); 
    Svvv = sum(v.^3); 
    Suvv = sum(u.*v.^2); 
    Svuu = sum(v.*u.^2);
    
    M_k = [Suu, Suv; Suv, Svv];
    RHS_k = 0.5 * [Suuu + Suvv; Svvv + Svuu];
    
    % 判断矩阵条件数，防止共线或数据不足导致奇异矩阵
    if rcond(M_k) < 1e-12
        residual_center = 0; % 拟合失败，不进行修正
    else
        center_uv = M_k \ RHS_k;
        xc = center_uv(1) + x_m;
        yc = center_uv(2) + y_m;
        residual_center = xc + 1i * yc;
    end
    
    % 减去圆心，得到修正后的纯动态分量
    dynamic_ref = dynamic_ref_raw - residual_center;
    
    % [原有逻辑] 使用修正后的 dynamic_ref 继续处理
    % ==========================================================
    
    signal = Sn .* conj(dynamic_ref);
    final_signal = abs(Sn) .* exp(1i * angle(signal));
    
    if strcmp(return_type, 'signal')
        output = final_signal; 
        return; 
    end
    
    % 滤波与平滑处理
    signal_hampel = hampel(real(final_signal), HampelWin, HampelStd) + ...
                    1i * hampel(imag(final_signal), HampelWin, HampelStd);
    signal_smooth = smooth(real(signal_hampel), SmoothWin) + ...
                    1i * smooth(imag(signal_hampel), SmoothWin);
    
    if strcmp(return_type, 'phase')
        output = angle(signal_smooth); 
    else
        error('未知的返回类型'); 
    end
end