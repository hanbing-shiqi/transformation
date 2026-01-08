function plot_tracking_error_cdf_multi(velocity, actual_time, actual_phase, method_name, data_filename_short, save_dir, L1_static, rx_distance)
% PLOT_TRACKING_ERROR_CDF_MULTI 计算并绘制相位与距离误差的CDF (批量处理版)
%
% 输入:
%   velocity:            速度 (mm/s)
%   actual_time:         实际的时间向量 (截取后的)
%   actual_phase:        实际测量并融合后的相位向量 (已对齐零点)
%   method_name:         方法名称
%   data_filename_short: 文件名短标识
%   save_dir:            保存文件夹路径 (如果为空则不保存)
%   L1_static:           L1 距离 (mm)
%   rx_distance:         Rx 间距 (mm)

    %% 1. 物理参数定义与理论计算
    % 使用统一函数计算所有指标
    err_stats = calculate_tracking_errors(velocity, actual_time, actual_phase, L1_static, rx_distance, data_filename_short);
    
    phase_gt = err_stats.phase_gt;
    phase_error_rad = err_stats.phase_error_rad;
    distance_error_mm = err_stats.distance_error_mm;
    mae_rad = err_stats.mae_rad;
    mae_m = err_stats.mae_mm;
    mre_val = err_stats.mre;
    
    lambda = 56.4; % 仅用于绘图时的坐标轴计算

    c_dark_blue  = [55, 103, 149] / 255;
    c_light_blue = [114, 188, 213] / 255;
    c_orange     = [231, 98, 84] / 255;
    c_gray       = [155, 142, 149] / 255;
    c_yellow     = [255, 208, 111] / 255;

    % --- 计算 CDF 数据 ---
    % 1. 相位 CDF
    sorted_error_rad = sort(phase_error_rad);
    cdf_y_rad = (1:length(sorted_error_rad)) / length(sorted_error_rad);
    
    % 2. 距离 CDF
    sorted_error_m = sort(distance_error_mm);
    cdf_y_m = (1:length(sorted_error_m)) / length(sorted_error_m);
    
    fprintf('[%s] 误差统计:\n', method_name);
    fprintf('  - Phase: MAE = %.4f rad', mae_rad);
    fprintf('  - Dist : MAE = %.4f mm', mae_m);
    fprintf('  - MRE  : %.2f%%\n', mre_val * 100);

    %% 3. 动态 X轴范围计算 (4倍误差向上取整)
    
    % 相位: 直接向上取整到整数 (例如 0.2 -> 1 rad)
    xlim_rad_val = ceil(4 * mae_rad);
    if xlim_rad_val < 1, xlim_rad_val = 1; end % 保证至少展示到1
    
    % 距离: 向上取整到最近的毫米
    xlim_m_val = xlim_rad_val * (lambda / (2 * pi));
    % 假如误差非常大, 确保至少展示一定范围
    if xlim_m_val < 20, xlim_m_val = 20; end 

    %% 4. 绘图 (1行3列)

    switch method_name
        case 'SPR-Means'
            color = c_dark_blue;
        case 'Means-Circle'
            color = [0, 0, 139] / 255; % 这里的颜色可以自定义，例如 DarkBlue
        case 'SPR-SDA'
            color = c_orange;
        case 'SPR-OPT'
            color = c_light_blue;
        case 'Ratio-Caculation' 
            color = c_yellow; 
        % --------------------
        otherwise
            % 添加一个默认处理防止报错，兼容其他命名
            if contains(method_name, 'Means'), color = c_dark_blue;
            elseif contains(method_name, 'SDA'), color = c_orange;
            elseif contains(method_name, 'Ratio'), color = c_yellow;
            else, color = c_light_blue;
            end
    end
    
    fig1 = figure('Name', sprintf('%s: 跟踪与误差分析', method_name), 'Position', [300, 300, 1200, 400], 'Visible', 'off'); % 默认不显示，直接保存
    
    % --- 子图1: 跟踪曲线对比 ---
    subplot(1, 3, 1);
    plot(actual_time, phase_gt, 'k--', 'Color',c_gray, 'LineWidth', 2.5 , 'DisplayName', 'Ground Truth');
    hold on;
    plot(actual_time, actual_phase, 'r-', 'Color',color,'LineWidth', 2.5, 'DisplayName', 'Measured');
    hold off;
    grid on; box on;
    xlabel('Time (s)','FontSize',18); ylabel('Phase (rad)','FontSize',18);
    title(method_name,'FontSize', 18, 'FontWeight', 'bold'); 

    legend('Location', 'northwest','FontSize',14);
    
    % --- 子图2: 相位误差 CDF (Rad) ---
    subplot(1, 3, 2);
    plot(sorted_error_rad, cdf_y_rad, 'b-', 'LineWidth', 2.5);
    grid on; box on;
    xlabel('Phase Error (rad)'); ylabel('CDF');
    title(sprintf('Phase Error CDF\n(MAE: %.3f rad)', mae_rad));
    xlim([0, xlim_rad_val]); % 动态调整
    ylim([0, 1.05]);
    
    % --- 子图3: 距离误差 CDF (Meter) ---
    subplot(1, 3, 3);
    plot(sorted_error_m, cdf_y_m, 'm-', 'LineWidth', 2.5);
    grid on; box on;
    xlabel('Distance Error (mm)'); ylabel('CDF');
    title(sprintf('Distance Error CDF\n(MAE: %.4f mm | MRE: %.2f%%)', mae_m, mre_val * 100));
    xlim([0, xlim_m_val]); % 动态调整
    ylim([0, 1.05]);
    
    %% 5. 保存图片
    if ~isempty(save_dir)
        if ~exist(save_dir, 'dir'), mkdir(save_dir); end
        
        % date_str = datestr(now, 'mmdd');
        % filename_base = sprintf('%s_%s_%s', method_name, data_filename_short, date_str);
        filename_base = sprintf('%s_%s', method_name, data_filename_short);
        
        save_path = fullfile(save_dir, sprintf('%s_Analysis.png', filename_base));
        saveas(fig1, save_path);
        fprintf('已保存相位变化与cdf图片: %s\n', save_path);
    end
    close(fig1); % 关闭图形窗口以节省内存

end
