function plot_combined_methods_comparison_multi(velocity, comparison_data, data_filename_short, save_dir, L1_static, rx_distance, selected_methods)
% PLOT_COMBINED_METHODS_COMPARISON_MULTI 绘制多方法综合对比图 (批量处理版)
%
% 输入:
%   velocity:            速度 (mm/s)
%   comparison_data:     结构体数组，包含字段 .name, .time, .phase
%   data_filename_short: 文件标识
%   save_dir:            保存文件夹路径
%   L1_static:           L1 距离 (mm)
%   rx_distance:         Rx 间距 (mm)
%   selected_methods:    (可选) 要绘制的方法名称列表 cell 数组

    if nargin < 7 || isempty(selected_methods)
        selected_methods = {}; % 为空则绘制所有
    end

    %% 1. 物理参数与颜色定义
    % L1_static 由参数传入
    % rx_distance 由参数传入
    lambda = 56.4;    % mm
    l_base = 2 * sqrt(L1_static^2 + (rx_distance/2)^2);
    
    % 统一颜色标准
    colors.circle   = [240 128 128] / 255; % Light Coral (CircleFit)
    colors.new_means = [46, 139, 87] / 255; % Sea Green (Means-Circle)
    colors.means = [55, 103, 149] / 255;  % Dark Blue (SPR-Means)
    colors.sda   = [231, 98, 84] / 255;   % Orange (SDA)
    colors.opt   = [114, 188, 213] / 255; % Light Blue (SPR-Search)
    colors.gt    = [155, 142, 149] / 255; % Gray (GT)

    %% 2. 初始化画布
    fig_comp = figure('Name', '多方法综合对比分析', 'Position', [400, 300, 1500, 400], 'Visible', 'off');
    
    ax1 = subplot(1, 3, 1); hold on; grid on; box on; title('Phase Tracking Comparison', 'FontSize', 18, 'FontWeight', 'bold');
    xlabel('Time (s)', 'FontSize', 18); ylabel('Phase (rad)', 'FontSize', 18);
    
    ax2 = subplot(1, 3, 2); hold on; grid on; box on; title('Phase Error CDF', 'FontSize', 18, 'FontWeight', 'bold');
    xlabel('Phase Error (rad)', 'FontSize', 18); ylabel('CDF', 'FontSize', 18);
    
    ax3 = subplot(1, 3, 3); hold on; grid on; box on; title('Distance Error CDF', 'FontSize', 18, 'FontWeight', 'bold');
    xlabel('Distance Error (mm)', 'FontSize', 18); ylabel('CDF', 'FontSize', 18);

    % 绘制 Ground Truth (以第一组数据的时间轴为基准)
    if ~isempty(comparison_data)
        ref_time = comparison_data(1).time;
        first_phase = comparison_data(1).phase;
        
        % 使用统一函数计算 GT (仅为了获取 phase_gt)
        err_stats_gt = calculate_tracking_errors(velocity, ref_time, first_phase, L1_static, rx_distance, data_filename_short);
        phase_gt_plot = err_stats_gt.phase_gt;
        
        plot(ax1, ref_time, phase_gt_plot, '--', 'Color', colors.gt, 'LineWidth', 3, 'DisplayName', 'Ground Truth');
    end

    %% 3. 遍历数据绘制
    max_mae_rad = 0; % 用于动态调整坐标轴
    
    % 过滤要绘制的方法
    methods_to_plot_indices = [];
    if isempty(selected_methods)
        methods_to_plot_indices = 1:length(comparison_data);
    else
        for i = 1:length(comparison_data)
            if any(strcmpi(selected_methods, comparison_data(i).name))
                methods_to_plot_indices = [methods_to_plot_indices, i];
            end
        end
    end

    for i = methods_to_plot_indices
        method_name = comparison_data(i).name;
        act_time = comparison_data(i).time;
        act_phase = comparison_data(i).phase;
        
        % 3.1 匹配颜色与线性
        if strcmpi(method_name, 'Means-Circle')
             col = colors.new_means; lw = 3; ls = '-';
        elseif contains(method_name, 'Circle')
            col = colors.circle; lw = 3; ls = '-';
        elseif contains(method_name, 'Means')
            col = colors.means; lw = 3; ls = '-';
        elseif contains(method_name, 'SDA')
            col = colors.sda; lw = 3; ls = '-';
        else
            col = colors.opt; lw = 3; ls = '-.';
        end
        
        % 3.2 使用统一函数计算误差
        err_stats = calculate_tracking_errors(velocity, act_time, act_phase, L1_static, rx_distance, data_filename_short);
        
        mae_rad = err_stats.mae_rad;
        mae_mm = err_stats.mae_mm;
        mre_val = err_stats.mre;
        err_rad = err_stats.phase_error_rad;
        err_mm = err_stats.distance_error_mm;
        
        if mae_rad > max_mae_rad, max_mae_rad = mae_rad; end

        % 3.3 绘图
        % Tracking
        plot(ax1, act_time, act_phase, 'LineStyle', ls, 'Color', col, 'LineWidth', lw, 'DisplayName', method_name);
        
        % CDF Calculation
        sorted_rad = sort(err_rad);
        sorted_mm = sort(err_mm);
        y_cdf = (1:length(sorted_rad)) / length(sorted_rad);
        
        % Phase CDF
        plot(ax2, sorted_rad, y_cdf, 'Color', col, 'LineWidth', 3, ...
            'DisplayName', sprintf('%s (MAE: %.2f rad)', method_name, mae_rad));
            
        % Distance CDF
        plot(ax3, sorted_mm, y_cdf, 'Color', col, 'LineWidth', 3, ...
            'DisplayName', sprintf('%s (MAE: %.2f mm | MRE: %.2f%%)', method_name, mae_mm, mre_val * 100));
    end

    %% 4. 调整视图细节
    legend(ax1, 'Location', 'best');
    legend(ax2, 'Location', 'best');
    legend(ax3, 'Location', 'best');
    
    % 动态 X 轴
    xlim_rad = ceil(4 * max_mae_rad); 
    if xlim_rad < 1, xlim_rad = 1; end
    xlim(ax2, [0, xlim_rad]);
    xlim(ax3, [0, xlim_rad * (lambda / (2 * pi))]);
    ylim(ax2, [0, 1.05]); ylim(ax3, [0, 1.05]);

    %% 5. 保存
    if ~isempty(save_dir)
        if ~exist(save_dir, 'dir'), mkdir(save_dir); end
        
        % 构建文件名后缀
        if isempty(selected_methods)
            suffix = 'All';
        else
            % 简化方法名用于文件名 (例如 SPR-Means -> Means)
            short_names = cell(size(selected_methods));
            for k = 1:length(selected_methods)
                parts = split(selected_methods{k}, '-');
                if length(parts) > 1
                    short_names{k} = parts{2};
                else
                    short_names{k} = parts{1};
                end
            end
            suffix = strjoin(short_names, '_');
        end
        
        fname = sprintf('Combined_Comparison_%s_%s.png', suffix, data_filename_short);
        saveas(fig_comp, fullfile(save_dir, fname));
        fprintf('综合对比图已保存: %s\n', fullfile(save_dir, fname));
    end
    close(fig_comp);
end
