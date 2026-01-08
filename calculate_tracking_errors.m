function errors = calculate_tracking_errors(velocity, time_vec, measured_phase, L1_static, rx_distance, case_name)
% CALCULATE_TRACKING_ERRORS 集中计算跟踪误差指标
%
% 输入:
%   velocity:       速度 (mm/s)
%   time_vec:       时间向量 (s)
%   measured_phase: 测量相位 (rad)
%   L1_static:      L1 距离 (mm)
%   rx_distance:    Rx 间距 (mm)
%   case_name:      (可选) 实验情况名称，用于特殊轨迹判断
%
% 输出:
%   errors 结构体，包含:
%     .mae_rad           : 平均绝对相位误差 (rad)
%     .mae_mm            : 平均绝对距离误差 (mm)
%     .mre               : 平均相对误差 (百分比的小数形式)
%     .phase_gt          : 对齐后的理论相位 (rad)
%     .phase_error_rad   : 相位误差向量 (rad)
%     .distance_error_mm : 距离误差向量 (mm)
%     .diff_val          : 总相位变化差值 (rad) (用于兼容旧代码逻辑)

    %% 1. 物理参数与几何计算
    lambda = 56.4; % 波长 mm
    
    % 相对时间
    t_rel = time_vec - time_vec(1);
    
    % 几何路径计算
    if nargin >= 6 && (contains(case_name, 'twice') || contains(case_name, 'twice_temp'))
        a_t = zeros(size(t_rel));
        v_abs = abs(velocity); % 确保速度为正值用于计算
        if v_abs == 0, v_abs = 25; end % 防止除零，默认25
        
        if contains(case_name, 'twice_temp')
            % 模式: 靠近-停-远离-停-靠近-停-远离 (twice_temp)
            % 运动50mm -> 2s, 停2s
            T_move = 50 / v_abs; 
            T_stop = 2.0;
            
            for k = 1:length(t_rel)
                t = t_rel(k);
                if t <= T_move
                    % 第1段: 靠近 (0 -> -50)
                    a_t(k) = -v_abs * t;
                elseif t <= T_move + T_stop
                    % 第2段: 停止 (-50)
                    a_t(k) = -50;
                elseif t <= 2*T_move + T_stop
                    % 第3段: 远离 (-50 -> 0)
                    dt = t - (T_move + T_stop);
                    a_t(k) = -50 + v_abs * dt;
                elseif t <= 2*T_move + 2*T_stop
                    % 第4段: 停止 (0)
                    a_t(k) = 0;
                elseif t <= 3*T_move + 2*T_stop
                    % 第5段: 靠近 (0 -> -50)
                    dt = t - (2*T_move + 2*T_stop);
                    a_t(k) = -v_abs * dt;
                elseif t <= 3*T_move + 3*T_stop
                    % 第6段: 停止 (-50)
                    a_t(k) = -50;
                elseif t <= 4*T_move + 3*T_stop
                    % 第7段: 远离 (-50 -> 0)
                    dt = t - (3*T_move + 3*T_stop);
                    a_t(k) = -50 + v_abs * dt;
                else
                    % 结束
                    a_t(k) = 0;
                end
            end
        else
            % 模式: 靠近-远离-靠近-远离 (twice, 无停止)
            T_move = 50 / v_abs;
            
            for k = 1:length(t_rel)
                t = t_rel(k);
                if t <= T_move
                    % 第1段: 靠近 (0 -> -50)
                    a_t(k) = -v_abs * t;
                elseif t <= 2*T_move
                    % 第2段: 远离 (-50 -> 0)
                    dt = t - T_move;
                    a_t(k) = -50 + v_abs * dt;
                elseif t <= 3*T_move
                    % 第3段: 靠近 (0 -> -50)
                    dt = t - 2*T_move;
                    a_t(k) = -v_abs * dt;
                elseif t <= 4*T_move
                    % 第4段: 远离 (-50 -> 0)
                    dt = t - 3*T_move;
                    a_t(k) = -50 + v_abs * dt;
                else
                    a_t(k) = 0;
                end
            end
        end
    else
        % 默认匀速直线运动
        a_t = velocity * t_rel; 
    end

    L3_t = L1_static + a_t; 
    L4_t = sqrt(L3_t.^2 + (rx_distance/2)^2);
    
    % 总反射路径长度 (往返)
    l2_t = 2 * L4_t; 
    
    % 基准长度
    l_base = 2 * sqrt(L1_static^2 + (rx_distance/2)^2);
    
    % 路径变化长度
    l_diff_t = l2_t - l_base;
    
    % 理论相位变化 (弧度)
    theta_theory_change = l_diff_t * (2 * pi / lambda);
    
    %% 2. 鲁棒的 GT 对齐
    % 使用前 N 个点的均值进行对齐，消除单点噪声导致的整体偏移
    N_align = 30; 
    if length(measured_phase) > N_align
        start_meas_avg = mean(measured_phase(1:N_align));
        start_gt_avg = mean(theta_theory_change(1:N_align));
        phase_gt = theta_theory_change - start_gt_avg + start_meas_avg;
    else
        % 数据过短，回退到单点对齐
        phase_gt = theta_theory_change - theta_theory_change(1) + measured_phase(1);
    end

    %% 3. 误差计算
    % 相位误差
    phase_error_rad = abs(measured_phase - phase_gt) / 2;  % 除以2只算一条反射路径变化的误差
    
    % 距离误差
    distance_error_mm = phase_error_rad * (lambda / (2 * pi)) / 2;
    
    % MAE 指标
    mae_rad = mean(phase_error_rad);
    mae_mm = mean(distance_error_mm);

    %% 4. 鲁棒的 MRE 计算
    % 使用首尾 N 个点的均值计算总变化，避免单点跳变影响
    if length(measured_phase) > N_align
        end_meas_avg = mean(measured_phase(end-N_align+1:end));
        start_meas_avg_mre = mean(measured_phase(1:N_align));
        total_measured_change = abs(end_meas_avg - start_meas_avg_mre);
        
        end_gt_avg = mean(phase_gt(end-N_align+1:end));
        start_gt_avg_mre = mean(phase_gt(1:N_align));
        total_gt_change = abs(end_gt_avg - start_gt_avg_mre);
    else
        total_gt_change = abs(phase_gt(end) - phase_gt(1));
        total_measured_change = abs(measured_phase(end) - measured_phase(1));
    end

    if total_gt_change < 1e-6
        mre_val = 0; 
    else
        mre_val = abs(total_measured_change - total_gt_change) / total_gt_change;
    end
    
    % 兼容旧逻辑的 diff_val (总变化量的差值)
    diff_val = abs(total_measured_change - total_gt_change);

    %% 5. 打包输出
    errors.mae_rad = mae_rad;
    errors.mae_mm = mae_mm;
    errors.mre = mre_val;
    errors.phase_gt = phase_gt;
    errors.phase_error_rad = phase_error_rad;
    errors.distance_error_mm = distance_error_mm;
    errors.diff_val = diff_val;
    
end