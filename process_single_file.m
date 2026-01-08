function method_diffs = process_single_file(FileName, rep_idx, L1_static, rx_distance, velocity, ...
    SUB_CARRIER_INDEX, Sn_ant, Sp_ant, Sm_ant, ...
    time_determent, static_window_duration, ...
    CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, ...
    num_clusters, target_sc_index_for_plot, ...
    is_plot_trajectory_mode, is_fused_plot_mode, is_plot_individual_cdf, ...
    dir_tracking, dir_insight, dir_clustering, is_plot_combined_comparison, ...
    is_plot_truedata_insight_mode, selected_methods_for_plot,is_plot_rawSignal_insight, ...
    is_plot_meansSearch_insight, is_plot_meansCircle_insight,is_plot_meansComparison_insight, is_use_fused_phase)

    method_diffs = struct('name', {}, 'diff', {});
    [~, data_filename_stem, ~] = fileparts(FileName);

    % --- 1. 读取并解析数据文件 ---
    [csi_value_raw_main, Time_Stamp_main] = parse_csi_data(FileName);
    N = size(csi_value_raw_main, 1);

    % --- 全局时间戳与索引 ---
    ts = Time_Stamp_main;
    dt = median(diff(ts));
    
    % 确定起止时间
    metric_mode_flag = 0;
    if length(time_determent) == 2
        time_start = time_determent(1);
        time_end = time_determent(2);
        metric_mode_flag = 1;
    elseif time_determent == 1
        metric_mode_flag = 1;
        ideal_start = 2;
        
        % 特殊情况的时间覆盖
        if contains(data_filename_stem, 'twice_temp')
            ideal_end = ideal_start + 14; % 2s + 14s = 16s
        elseif contains(data_filename_stem, 'twice')
            ideal_end = ideal_start + 8;  % 2s + 8s = 10s
        else
            ideal_end = 7;
        end
        
        time_start = ideal_start;
        time_end = ideal_end;
    else
        % 自动检测逻辑 (如果需要)
        % 这里简化处理，如果需要自动检测请引入 auto_detect_trend
        warning('自动检测模式未在此脚本完全实现，使用默认时间 2-7s');
        time_start = 2;
        time_end = 7;
    end
    
    [~, start_idx] = min(abs(ts - time_start));
    [~, end_idx]   = min(abs(ts - time_end));
    q_range = [500:800, (N-700):(N-400)]; 

    static_len_idx = round(static_window_duration / dt);
    if start_idx - static_len_idx < 1
        start_idx = static_len_idx + 10;
        time_start = ts(start_idx);
    end

    % --- 2. 遍历所有子载波进行处理 ---
    num_subcarriers = length(SUB_CARRIER_INDEX);
    phase_methods = 6; % 增加 Means-Circle 到第6位
    q_methods = 5;

    all_results = struct();
    all_results.q_values = zeros(num_subcarriers, q_methods, 'like', 1j);
    all_results.phases = cell(num_subcarriers, phase_methods);
    all_results.dynamic_refs = cell(num_subcarriers, phase_methods);
    all_results.times = zeros(num_subcarriers, q_methods);

    for sc_idx = 1:num_subcarriers
        current_sc = SUB_CARRIER_INDEX(sc_idx);
        
        Sn_stream = csi_value_raw_main(:, Sn_ant, current_sc);
        Sp_stream = csi_value_raw_main(:, Sp_ant, current_sc);
        Sm_stream = csi_value_raw_main(:, Sm_ant, current_sc);

        static_len_idx = round(static_window_duration / dt);
        init_static_indices = max(1, start_idx - static_len_idx) : start_idx;
        final_static_indices = end_idx : min(length(Sn_stream), end_idx + static_len_idx);

        % --- 计算原始数据的点差相位 ---
        % raw_phase_diff = [diff(angle(Sn_stream)),0]; 
        % Sn_diff = abs(Sn_stream).* exp(1i * raw_phase_diff);
        % Sn_stream = Sn_diff;
        % raw_phase_smooth = raw_phase_diff;
        raw_phase_smooth = angle(Sn_stream);

        % --- 方法一: 原始q值 ---
        t_start = tic;
        q1 = mean(Sn_stream(q_range) ./ Sp_stream(q_range));
        t_q1 = toc(t_start);
        
        % --- 方法二: r≈1近似法 ---
        t_start = tic;
        phase_orig_temp = calculate_phase(Sn_stream, Sp_stream, Sm_stream, q1, CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, 'phase');
        theta = phase_orig_temp(end_idx) - phase_orig_temp(start_idx);
        k = exp(1j * theta);
        
        s1_start = mean(Sn_stream(init_static_indices));
        s2_start = mean(Sp_stream(init_static_indices));
        n = s2_start / s1_start;

        s1_end = mean(Sn_stream(final_static_indices));
        s2_end = mean(Sp_stream(final_static_indices));
        m = s2_end / s1_end;

        denominator_approx = 1 - k;
        if abs(denominator_approx) < 1e-9; denominator_approx = 1e-9; end
        alpha_est_approx = (m - k * n) / denominator_approx;
        q2 = 1 / alpha_est_approx;
        t_q2 = toc(t_start);

        % --- 方法三: 最优化搜索法 ---
        t_start = tic;
        try
            base_signal = calculate_phase(Sn_stream, Sp_stream, Sm_stream, q2, CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, 'signal');
            % base_signal = phase_orig_temp;
            S1_mag_mean = mean(abs(base_signal(init_static_indices)));
            S1_prime_mag_mean = mean(abs(base_signal(final_static_indices)));
            a_assumed = (S1_mag_mean + S1_prime_mag_mean) / 2;
            phi = theta; 

            % --- 优化 b 的搜索范围 ---
            % 原逻辑: b_search_space = linspace(0, a_assumed / 4, 100);
            % 新逻辑: 根据信号幅度的动态范围自适应估计 b
            amp_max = max(abs(base_signal));
            amp_min = min(abs(base_signal));
            b_rough = (amp_max - amp_min) / 2; % 粗略估计半径
            
            % 设定上限: 估计值的2倍，或者静态分量的0.8倍(防止b接近a导致不稳定)
            % 如果信号波动极小(b_rough很小)，则给一个默认的宽松范围(如0.3*a)
            if b_rough < a_assumed * 0.05
                b_upper_limit = a_assumed * 0.3;
            else
                b_upper_limit = min(b_rough * 2.0, a_assumed * 0.8);
            end
            
            b_search_space = linspace(0, b_upper_limit, 100);
            
            theta_search_space = linspace(0, 2*pi, 360);
            min_cost = inf; b_best = NaN; theta_best_initial = NaN;
            cost_function = @(a, b, th, ph, s1_mag, s1p_mag) ...
                (s1_mag - abs(a + b * exp(1j * th)))^2 + ...
                (s1p_mag - abs(a + b * exp(1j * (th + ph))))^2;
            for j_b = 1:length(b_search_space)
                for k_th = 1:length(theta_search_space)
                    current_cost = cost_function(a_assumed, b_search_space(j_b), theta_search_space(k_th), phi, S1_mag_mean, S1_prime_mag_mean);
                    if current_cost < min_cost
                        min_cost = current_cost;
                        b_best = b_search_space(j_b);
                        theta_best_initial = theta_search_space(k_th);
                    end
                end
            end
            
            r_estimated = (a_assumed + b_best * exp(1j * (theta_best_initial + phi))) / ...
                          (a_assumed + b_best * exp(1j * theta_best_initial));
            
            denominator_opt = r_estimated - k;
            if abs(denominator_opt) > 1e-6
                alpha_est_optimal = (m * r_estimated - k * n) / denominator_opt;
                if abs(alpha_est_optimal) > 1e-9
                    q3 = 1 / alpha_est_optimal;
                else
                    q3 = q2;
                end
            else
                q3 = q2;
            end
        catch 
            q3 = q2;
        end    
        t_q3 = toc(t_start);

        % --- 方法四: 圆拟合法 (SPR-CircleFit) [新增] ---
        % 原理: 运动状态下 Sn/Sp 的比值轨迹为圆, 圆心即为静态比值 q
        t_start = tic;
        % try
        %     % 1. 提取运动段数据 (仅运动时比值才会画圆)
        %     fit_indices = start_idx:end_idx; 
        % 
        %     % 2. 计算比值轨迹 Z
        %     Z_ratio = Sn_stream(fit_indices) ./ Sp_stream(fit_indices);
        % 
        %     % 3. Kasa 圆拟合算法 (代数最小二乘解)
        %     X_k = real(Z_ratio);
        %     Y_k = imag(Z_ratio);
        % 
        %     x_m = mean(X_k);
        %     y_m = mean(Y_k);
        % 
        %     u = X_k - x_m;
        %     v = Y_k - y_m;
        % 
        %     Suu = sum(u.^2);
        %     Svv = sum(v.^2);
        %     Suv = sum(u.*v);
        %     Suuu = sum(u.^3);
        %     Svvv = sum(v.^3);
        %     Suvv = sum(u.*v.^2);
        %     Svuu = sum(v.*u.^2);
        % 
        %     % 求解线性方程组 M * [uc; vc] = RHS
        %     M_k = [Suu, Suv; Suv, Svv];
        %     RHS_k = 0.5 * [Suuu + Suvv; Svvv + Svuu];
        % 
        %     % 防止矩阵奇异 (例如静止不动时)
        %     if rcond(M_k) < 1e-12
        %         q4 = q1; % 拟合失败回退到均值法
        %     else
        %         center_uv = M_k \ RHS_k;
        %         center_x = center_uv(1) + x_m;
        %         center_y = center_uv(2) + y_m;
        %         q4 = center_x + 1j * center_y;
        %     end
        % catch
        %     q4 = q2; % 发生异常时回退
        % end
        
        % --- 方法五: 增强型圆拟合 (SPR-GeometricFit) ---
        try
            % 1. 提取数据
            fit_indices = start_idx:end_idx; 
            Z_ratio = Sn_stream(fit_indices) ./ Sp_stream(fit_indices);
            X_data = real(Z_ratio);
            Y_data = imag(Z_ratio);
            
            % 2. 第一步：Kasa 代数拟合 (作为初值)
            x_m = mean(X_data); y_m = mean(Y_data);
            u = X_data - x_m; v = Y_data - y_m;
            Suu = sum(u.^2); Svv = sum(v.^2); Suv = sum(u.*v);
            Suuu = sum(u.^3); Svvv = sum(v.^3); Suvv = sum(u.*v.^2); Svuu = sum(v.*u.^2);
            
            M_k = [Suu, Suv; Suv, Svv];
            RHS_k = 0.5 * [Suuu + Suvv; Svvv + Svuu];
            
            % 求解初值
            center_uv = M_k \ RHS_k;
            xc_init = center_uv(1) + x_m;
            yc_init = center_uv(2) + y_m;
            % 估计初始半径 (几何优化需要半径初值)
            r_init = mean(sqrt((X_data - xc_init).^2 + (Y_data - yc_init).^2));
            
            % 3. 第二步：几何优化 (Geometric Refinement)
            % 定义代价函数: sum( (dist_i - R)^2 )
            % params(1)=xc, params(2)=yc, params(3)=R
            cost_func = @(p) sqrt((X_data - p(1)).^2 + (Y_data - p(2)).^2) - p(3);
            
            % 设置初值
            p0 = [xc_init, yc_init, r_init];
            
            % 使用 fminsearch (无需工具箱) 或 lsqnonlin (需 Optimization Toolbox)
            % 这里使用 fminsearch 因为它兼容性最好，将平方和作为标量损失
            loss_scalar = @(p) sum(cost_func(p).^2);
            options = optimset('Display', 'off', 'TolX', 1e-6);
            p_opt = fminsearch(loss_scalar, p0, options);
            
            % 4. 输出最终结果
            q4 = p_opt(1) + 1j * p_opt(2);
            
        catch
            % 拟合失败降级处理
            q4 = q2; 
        end
        t_q4 = toc(t_start);

        all_results.times(sc_idx, :) = [t_q1, t_q2, t_q3, t_q4, t_q1];
        q_values_current_sc = [q1, q2, q3, q4, q1];
        all_results.q_values(sc_idx, :) = q_values_current_sc;
        for method_i = 1:phase_methods
            if method_i == 5
                all_results.phases{sc_idx,method_i} = raw_phase_smooth; 
                all_results.dynamic_refs{sc_idx, method_i} = [];
            elseif method_i == 1
                % 还原 SPR-Means 使用 calculate_phase
                [ph, dyn_ref] = calculate_phase(Sn_stream, Sp_stream, Sm_stream, q_values_current_sc(method_i), ...
                    CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, 'phase');
                all_results.phases{sc_idx, method_i} = ph;
                all_results.dynamic_refs{sc_idx, method_i} = dyn_ref;
            elseif method_i == 6
                % 新增 Means-Circle 使用 calculate_phase_circle
                % Means-Circle 对应的 q 值为 q5 (即 q1 的副本, method_idx=6 -> q_idx=5)
                [ph, dyn_ref] = calculate_phase_circle(Sn_stream, Sp_stream, Sm_stream, q_values_current_sc(5), ...
                    CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, 'phase');
                all_results.phases{sc_idx, method_i} = ph;
                all_results.dynamic_refs{sc_idx, method_i} = dyn_ref;
            else
                [ph, dyn_ref] = calculate_phase(Sn_stream, Sp_stream, Sm_stream, q_values_current_sc(method_i), ...
                    CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, 'phase');
                all_results.phases{sc_idx, method_i} = ph;
                all_results.dynamic_refs{sc_idx, method_i} = dyn_ref;
            end
        end
    end

    % --- 3. 聚类筛选、融合与综合对比 ---
    method_params = {
        struct('name', 'SPR-Means',      'method_idx', 1), ...
        struct('name', 'Means-Circle',   'method_idx', 6), ...
        struct('name', 'SPR-SDA',        'method_idx', 2), ...
        struct('name', 'SPR-Search',     'method_idx', 3), ...
        struct('name', 'SPR-CircleFit',  'method_idx', 4)  
        % struct('name', 'Ratio-Caculation', 'method_idx', 5) 
    };

    comp_list = struct('name', {}, 'time', {}, 'phase', {});
    comp_idx = 1;
    
    method_sc_map = containers.Map();

    for i = 1:length(method_params)
        param = method_params{i};
        
        % 确定对应的 q 值索引 (Means-Circle 使用 q5)
        if param.method_idx == 6
             q_idx = 5;
        else
             q_idx = param.method_idx;
        end

        all_method_phases = all_results.phases(:, param.method_idx);
        
        [fused_ph, m_ts, selected_indices] = analyze_and_plot_clustering(velocity, param.name, all_method_phases, SUB_CARRIER_INDEX, num_clusters, ...
            ts, time_start, time_end, metric_mode_flag, is_fused_plot_mode, data_filename_stem, is_plot_individual_cdf, ...
            dir_tracking, dir_clustering, L1_static, rx_distance);
            
        % --- 收集每个方法筛选出的最佳子载波数据 ---
        if ~isempty(selected_indices)
             mid_idx = round(length(selected_indices)/2);
             target_sc_idx_in_list = selected_indices(mid_idx);
             real_sc_idx = SUB_CARRIER_INDEX(target_sc_idx_in_list);
             
             sc_data = struct();
             sc_data.Sn = csi_value_raw_main(:, Sn_ant, real_sc_idx);
             sc_data.Sp = csi_value_raw_main(:, Sp_ant, real_sc_idx);
             % 注意：这里只取当前方法对应的 q 值 (使用 mapped q_idx)
             sc_data.q = all_results.q_values(target_sc_idx_in_list, q_idx);
             sc_data.dynamic_ref = all_results.dynamic_refs{target_sc_idx_in_list, param.method_idx};
             sc_data.fused_phase = fused_ph; % Store fused phase
             sc_data.sc_idx = real_sc_idx;
             
             method_sc_map(param.name) = sc_data;
        end
        
        % --- 使用统一函数计算指标 ---
        err_stats = calculate_tracking_errors(velocity, m_ts, fused_ph, L1_static, rx_distance, data_filename_stem);
        
        method_diffs(i).name = param.name;
        method_diffs(i).diff = err_stats.diff_val;
        method_diffs(i).mae_mm = err_stats.mae_mm;
        method_diffs(i).mre = err_stats.mre;
        method_diffs(i).mae = err_stats.mae_rad;
        method_diffs(i).time = sum(all_results.times(:, q_idx));
        
        % --- Added for external access ---
        method_diffs(i).fused_phase = fused_ph;
        method_diffs(i).motion_ts = m_ts;

        comp_list(comp_idx).name = param.name;
        comp_list(comp_idx).phase = fused_ph;
        comp_list(comp_idx).time = m_ts;
        comp_idx = comp_idx + 1;
    end
    
    % --- 绘制 TrueData Insight 对比图 (使用各方法筛选出的最佳子载波) ---
    if is_plot_truedata_insight_mode == 1 && ~isempty(method_sc_map)
        % 尝试获取 SPR-Means 的子载波索引作为文件名后缀 (如果没有则用第一个)
        if isKey(method_sc_map, 'SPR-Means')
            ref_sc = method_sc_map('SPR-Means').sc_idx;
        else
            keys_all = keys(method_sc_map);
            ref_sc = method_sc_map(keys_all{1}).sc_idx;
        end
        
        plot_truedata_insight(...
            method_sc_map, ...
            ts, ...
            [time_start, time_end], ...
            'Comparison', ...
            dir_insight, ... 
            sprintf('%s_SC%d_Fused', data_filename_stem, ref_sc),...
            is_plot_rawSignal_insight, ...
            is_plot_meansSearch_insight, ...
            is_plot_meansCircle_insight, ...
            is_plot_meansComparison_insight, ...
            is_use_fused_phase ... % 使用传入的 is_use_fused_phase
        );
    end

    % --- 3.3 综合对比绘图 ---
    if is_plot_combined_comparison == 1
        plot_combined_methods_comparison_multi(velocity, comp_list, data_filename_stem, dir_tracking, L1_static, rx_distance, selected_methods_for_plot);
    end
end
