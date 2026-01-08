function [fused_phase, motion_ts, selected_indices] = analyze_and_plot_clustering(velocity, method_name, all_method_phases, subcarrier_indices, num_clusters, ts, ...
    t_start, t_end, is_metric_mode, is_fused_plot_mode, data_filename_short, is_plot_individual_cdf, ...
    dir_tracking, dir_clustering, L1_static, rx_distance)
    
    num_subcarriers = length(all_method_phases);
    motion_indices = find(ts >= t_start & ts <= t_end);
    motion_ts = ts(motion_indices);
    
    % --- 1. 计算所有子载波的总相位变化 ---
    total_phase_changes = zeros(num_subcarriers, 1);
    aligned_phases = cell(num_subcarriers, 1);
    
    for i = 1:num_subcarriers
        phase_unwrapped = unwrap(all_method_phases{i});
        phase_segment = phase_unwrapped(motion_indices);
        aligned_phases{i} = phase_segment - phase_segment(1);
        total_phase_changes(i) = aligned_phases{i}(end);
    end

    % --- 2. 对总相位变化进行聚类 ---
    [cluster_idx, ~] = kmeans(total_phase_changes, num_clusters);
    
    best_cluster_id = -1;
    
    % 检查是否为 10mm 移动距离的情况
    is_10mm_case = contains(data_filename_short, '_10mm_');
    
    if is_10mm_case
        % 策略 A: 选择数量最多的类别
        max_members = -1;
        for k = 1:num_clusters
            num_members = sum(cluster_idx == k);
            if num_members > max_members
                max_members = num_members;
                best_cluster_id = k;
            end
        end
        % fprintf('检测到 10mm 情况，采用[数量最多]策略。选中类别 #%d (成员数: %d)\n', best_cluster_id, max_members);
    else
        % 策略 B: 选择均值离零点最远的类别 (默认)
        max_abs_mean = -1;
        for k = 1:num_clusters
            members_in_cluster = total_phase_changes(cluster_idx == k);
            num_members = length(members_in_cluster);
            if num_members == 0; continue; end
            current_mean = mean(members_in_cluster);
            if abs(current_mean) > max_abs_mean
                max_abs_mean = abs(current_mean);
                best_cluster_id = k;
            end
        end
        % fprintf('采用[均值最大]策略。选中类别 #%d (均值: %.4f)\n', best_cluster_id, max_abs_mean);
    end

    selected_indices = find(cluster_idx == best_cluster_id);
    
    % --- 3. 平均融合选出的子载波相位 ---
    phases_to_average = cell2mat(aligned_phases(selected_indices)');
    fused_phase = mean(phases_to_average, 2);

    % --- 4. 绘制融合图 (可选保存到 Clustering 文件夹) ---
    if is_fused_plot_mode == 1
        % 聚类结果图
        fig_cluster = figure('Name', sprintf('%s: 聚类筛选结果', method_name), 'Visible', 'off');
        hold on;
        colors = lines(num_clusters);
        for k = 1:num_clusters
            is_in_cluster = (cluster_idx == k);
            plot(total_phase_changes(is_in_cluster), zeros(sum(is_in_cluster), 1), 'o', ...
                'MarkerFaceColor', colors(k,:), 'MarkerEdgeColor', 'k', 'DisplayName', sprintf('类别 %d', k));
        end
        grid on; box on; title(sprintf('%s: 聚类结果', method_name)); legend;
        set(gca, 'YTick', []); 
        
        if ~isempty(dir_clustering)
            saveas(fig_cluster, fullfile(dir_clustering, sprintf('%s_%s_Clustering.png', method_name, data_filename_short)));
        end
        close(fig_cluster);

        % 融合相位图
        fig_fused = figure('Name', sprintf('%s: 平均融合结果', method_name), 'Visible', 'off');
        hold on;
        plot(motion_ts, phases_to_average, 'Color', [0.7 0.7 0.7]);
        h_fused = plot(motion_ts, fused_phase, 'r-', 'LineWidth', 2.5, 'DisplayName', '平均融合后相位');
        hold off; grid on; title(sprintf('%s: 融合相位', method_name)); xlabel('Time (s)'); ylabel('Phase (rad)'); legend(h_fused);
        
        if ~isempty(dir_clustering)
            saveas(fig_fused, fullfile(dir_clustering, sprintf('%s_%s_Fused.png', method_name, data_filename_short)));
        end
        close(fig_fused);
    end

    % --- 6. 调用CDF绘图函数 ---
    if is_metric_mode == 1  && is_plot_individual_cdf == 1
        plot_tracking_error_cdf_multi(velocity, motion_ts, fused_phase, method_name, data_filename_short, dir_tracking, L1_static, rx_distance);
    end
end
