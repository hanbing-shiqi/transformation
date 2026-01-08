 % =========================================================================
% --- 真实数据批量处理脚本 (V6.0 - 批量处理版) ---
%
% 基于 Real_ClusterPhase_time01.m 修改
% =========================================================================
clear; clc; close all;
rng(42); % 固定随机种子，确保 K-means 聚类结果可复现

%% --- 0. 配置参数 ---
addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..')));

% --- 实验情况列表 ---
% 格式: {'Case Name', Count}
cases = {
    % '1209_rail_3.2m_10mm_2', 9;
    '1209_rail_3.2m_20mm_4', 10;
    % '1209_rail_3.2m_30mm_6', 10;
    % '1209_rail_3.2m_40mm_8', 10;
    % '1209_rail_3.2m_50mm_10', 10;
    % '1209_rail_3.2m_60mm_12', 10;
    % '1209_rail_3.2m_70mm_14', 10;
    % '1209_rail_3.2m_80mm_16', 10;
    % '1209_rail_3.2m_90mm_18', 10;
    % '1209_rail_3.2m_twice_50mm_10', 1;
    % '1209_rail_3.2m_twice_50mm_25', 15;
    % '1209_rail_3.2m_twice_temp_50mm_25', 10;
    % '1209_rail_3.2m_rx3.2m_50mm_10', 5;
    % '1209_rail_3.2m_rx4m_50mm_10', 6;
    % '1209_rail_4.0m_30mm_6', 10;
    % '1209_rail_4.0m_50mm_10', 15;
    % '1209_rail_4.0m_rx4m_50mm_10', 4;
    % '1209_rail_4.8m_30mm_6', 10;
    % '1209_rail_4.8m_50mm_10', 10;
    % '1209_rail_6.4m_50mm_10', 10;
    % '1209_rail_7.2m_50mm_10', 10;
    % '1209_rail_8.0m_50mm_10', 10;
    % '1209_rail_8.8m_50mm_10', 10;
    % '1209_rail_9.6m_50mm_10', 10;
    % '1209_rail_10.4m_50mm_10', 15;
    % '1209_rail_10.4m_10mm_2', 15;
    % '1209_rail_11.2m_50mm_10', 10;
    % '1209_rail_11.2m_30mm_6', 7;
    % '1209_rail_12m_30mm_6', 5;
    % '1209_rail_12m_50mm_10', 5;
    % '1209_rail_12m_80mm_16', 10;

};

SUB_CARRIER_INDEX = 1:30;   % 处理所有30个子载波
Sn_ant = 1; Sp_ant = 2; Sm_ant = 1; % 天线组合

% --- 控制模块 ---
is_save_plots_mode = 1; % 强制保存
time_determent = 1; % 1: 指标计算模式(固定时间); 0: 自动检测模式
is_fused_plot_mode = 0; % 1: 绘制各个方法的融合情况和融合后相位； 0：不绘制
is_plot_individual_cdf = 0 ; % 1:绘制单独的相位变化和cdf图。0:不绘制
is_plot_combined_comparison = 1; % 1:绘制综合的相位变化和cdf图。 0: 不绘制
is_plot_trajectory_mode = 0; % 1:绘制信号的复平面图像。）0: 不绘制
is_plot_truedata_insight_mode = 1; % 1:绘制原始信号和SPR-Means对比图。 0: 不绘制

% plot_truedata的绘图控制
is_plot_rawSignal_insight = 0;  
is_plot_meansSearch_insight = 1;
is_plot_meansCircle_insight = 1;
is_plot_meansComparison_insight = 1;

is_use_fused_phase = 1; % 1: 使用融合后的相位构建信号; 0: 使用原始计算的相位

% 绘制方法选择 (用于 plot_combined_methods_comparison_multi)
% 可选: 'SPR-Means', 'SPR-SDA', 'SPR-Search', 'SPR-CircleFit'
selected_methods_for_plot = {'SPR-Means','SPR-Search','SPR-CircleFit','Means-Circle'}; 
% 参数配置: 仅对特定子载波绘图，避免生成太多窗口
target_sc_index_for_plot = 14; % 选中中间的子载波

static_window_duration = 0.1; % 用于计算静态参数的窗口时长 (s)

% --- 数据处理参数 ---
CSI_Hampel_Window = 300; 
CSI_Hampel_Std = 5;
CSI_Smooth_Window = 300;

% --- 聚类与融合参数 ---
num_clusters = 3; % 设定聚类数量

% --- 结果存储 ---
global_results = struct('case_name', {}, 'methods', {});


%% --- 1. 批量处理循环 ---
for case_idx = 1:size(cases, 1)

    case_name = cases{case_idx, 1};
    case_count = cases{case_idx, 2};
    
    fprintf('\n======================================================\n');
    fprintf('正在处理实验情况: %s (共 %d 个文件)\n', case_name, case_count);
    fprintf('======================================================\n');
    
    % --- 1.1 解析参数 ---
    % 默认值
    L1_static = 3200;
    rx_distance = 1600;
    velocity = -10; % 默认值，会被覆盖
    
    % 解析 L1 (例如 2.4m -> 2400)
    l1_match = regexp(case_name, 'rail_([\d\.]+)m', 'tokens');
    if ~isempty(l1_match)
        L1_static = str2double(l1_match{1}{1}) * 1000;
    end
    
    % 解析 rx_distance (例如 rx3.2m -> 3200)
    rx_match = regexp(case_name, 'rx([\d\.]+)m', 'tokens');
    if ~isempty(rx_match)
        rx_distance = str2double(rx_match{1}{1}) * 1000;
    else
        rx_distance = 1600; % 默认值
    end
    
    % 解析 velocity (例如 10mm_2 -> -2, 50mm_10 -> -10)
    % 查找 mm_ 后面的数字
    vel_match = regexp(case_name, 'mm_(\d+)', 'tokens');
    if ~isempty(vel_match)
        velocity = -1 * str2double(vel_match{1}{1});
    else
        vel_tokens = regexp(case_name, 'mm_(\d+)', 'tokens');
        if ~isempty(vel_tokens)
            velocity = -1 * str2double(vel_tokens{end}{1});
        end
    end
    
    fprintf('  -> 参数解析: L1=%.0f mm, Rx_Dist=%.0f mm, Velocity=%.0f mm/s\n', ...
        L1_static, rx_distance, velocity);
        
    % --- 1.2 创建保存目录 ---
    if is_save_plots_mode
        base_save_dir = fullfile('figure_fivemethod_insight_0107_fusedphase', case_name);
        if ~exist(base_save_dir, 'dir'), mkdir(base_save_dir); end
        
        dir_tracking = fullfile(base_save_dir, 'Tracking_CDF');
        dir_insight = fullfile(base_save_dir, 'Insight_Trajectory');
        dir_clustering = fullfile(base_save_dir, 'Clustering'); % 如果需要保存聚类图
        
        if ~exist(dir_tracking, 'dir'), mkdir(dir_tracking); end
        if ~exist(dir_insight, 'dir'), mkdir(dir_insight); end
        if ~exist(dir_clustering, 'dir'), mkdir(dir_clustering); end
    else
        dir_tracking = '';
        dir_insight = '';
        dir_clustering = '';
    end

    % --- 1.3 循环处理每个重复文件 ---
    case_vals_diff = containers.Map(); % 用于存储每个方法的差值列表
    case_vals_mae_mm = containers.Map(); % 用于存储每个方法的距离误差 MAE 列表
    case_vals_mre = containers.Map();  % 用于存储每个方法的 MRE 列表
    case_vals_mae = containers.Map();  % 用于存储每个方法的 MAE (Rad) 列表
    case_vals_time = containers.Map(); % 用于存储每个方法的计算时间列表

    for rep_idx = 1:case_count
        FileName = sprintf('1209-data/%s_%d.dat', case_name, rep_idx);
        
        if ~isfile(FileName)
            fprintf('  [警告] 文件不存在: %s (跳过)\n', FileName);
            continue;
        end
        
        fprintf('\n  >>> 处理文件 (%d/%d): %s\n', rep_idx, case_count, FileName);
        
        try
            file_diffs = process_single_file(FileName, rep_idx, L1_static, rx_distance, velocity, ...
                SUB_CARRIER_INDEX, Sn_ant, Sp_ant, Sm_ant, ...
                time_determent, static_window_duration, ...
                CSI_Hampel_Window, CSI_Hampel_Std, CSI_Smooth_Window, ...
                num_clusters, target_sc_index_for_plot, ...
                is_plot_trajectory_mode, is_fused_plot_mode, is_plot_individual_cdf, ...
                dir_tracking, dir_insight, dir_clustering, is_plot_combined_comparison, ...
                is_plot_truedata_insight_mode, selected_methods_for_plot, ...
                is_plot_rawSignal_insight, is_plot_meansSearch_insight, is_plot_meansCircle_insight,is_plot_meansComparison_insight, ...
                is_use_fused_phase); % 传入 is_use_fused_phase 参数
            
            % 存储值
            for k = 1:length(file_diffs)
                m_name = file_diffs(k).name;
                val_d = file_diffs(k).diff;
                val_m = file_diffs(k).mre;
                val_mae = file_diffs(k).mae;
                val_mae_mm = file_diffs(k).mae_mm;
                val_t = file_diffs(k).time;
                
                if isKey(case_vals_diff, m_name)
                    case_vals_diff(m_name) = [case_vals_diff(m_name), val_d];
                    case_vals_mae_mm(m_name) = [case_vals_mae_mm(m_name), val_mae_mm];
                    case_vals_mre(m_name)  = [case_vals_mre(m_name), val_m];
                    case_vals_mae(m_name)  = [case_vals_mae(m_name), val_mae];
                    case_vals_time(m_name) = [case_vals_time(m_name), val_t];
                else
                    case_vals_diff(m_name) = val_d;
                    case_vals_mae_mm(m_name) = val_mae_mm;
                    case_vals_mre(m_name)  = val_m;
                    case_vals_mae(m_name)  = val_mae;
                    case_vals_time(m_name) = val_t;
                end
            end

        catch ME
            fprintf('  [错误] 处理文件 %s 时出错: %s\n', FileName, ME.message);
        end
    end

    % --- 1.4 计算平均值 (去掉最好和最坏) 并存储 ---
    method_keys = case_vals_diff.keys;
    case_methods_res = struct('name', {}, 'avg_diff', {}, 'avg_mae_mm', {}, 'avg_mre', {}, 'avg_mae', {}, 'avg_time', {});
    for k = 1:length(method_keys)
        m_name = method_keys{k};
        
        vals_diff = case_vals_diff(m_name);
        vals_mae_mm = case_vals_mae_mm(m_name);
        vals_mre = case_vals_mre(m_name);
        vals_mae = case_vals_mae(m_name);
        vals_time = case_vals_time(m_name);
        
        % 去掉一个最低分 (如果数量足够)
        if length(vals_diff) > 2
            vals_diff_sorted = sort(vals_diff);
            vals_diff_trimmed = vals_diff_sorted(1:end-1);
            avg_val = mean(vals_diff_trimmed);
        else
            avg_val = mean(vals_diff);
        end
        
        if length(vals_mae_mm) > 2
            vals_mae_mm_sorted = sort(vals_mae_mm);
            vals_mae_mm_trimmed = vals_mae_mm_sorted(2:end-1);
            avg_mae_mm = mean(vals_mae_mm_trimmed);
        else
            avg_mae_mm = mean(vals_mae_mm);
        end
        
        if length(vals_mre) > 2
            vals_mre_sorted = sort(vals_mre);
            vals_mre_trimmed = vals_mre_sorted(2:end-1);
            avg_mre = mean(vals_mre_trimmed);
        else
            avg_mre = mean(vals_mre);
        end
        
        if length(vals_mae) > 2
            vals_mae_sorted = sort(vals_mae);
            vals_mae_trimmed = vals_mae_sorted(2:end-1);
            avg_mae = mean(vals_mae_trimmed);
        else
            avg_mae = mean(vals_mae);
        end

        if length(vals_time) > 2
            vals_time_sorted = sort(vals_time);
            vals_time_trimmed = vals_time_sorted(2:end-1);
            avg_time = mean(vals_time_trimmed);
        else
            avg_time = mean(vals_time);
        end
        
        case_methods_res(k).name = m_name;
        case_methods_res(k).avg_diff = avg_val;
        case_methods_res(k).avg_mae_mm = avg_mae_mm;
        case_methods_res(k).avg_mre = avg_mre;
        case_methods_res(k).avg_mae = avg_mae;
        case_methods_res(k).avg_time = avg_time;
    end
    global_results(case_idx).case_name = case_name;
    global_results(case_idx).methods = case_methods_res;

end

fprintf('\n======================================================\n');
fprintf('所有任务处理完成。\n');
fprintf('======================================================\n');

%% --- 打印最终统计报告 ---
fprintf('\n\n######################################################\n');
fprintf('                  最终统计报告\n');
fprintf('######################################################\n');
fprintf('%-40s | %-15s | %-15s | %-15s | %-15s | %-15s | %-15s\n', 'Case Name', 'Method', 'Avg Diff (Rad)', 'Avg MAE (mm)', 'Avg MRE (%)', 'Avg MAE (Rad)', 'Avg Time (s)');
fprintf('--------------------------------------------------------------------------------------------------------------------------------------------------\n');

for i = 1:length(global_results)
    c_name = global_results(i).case_name;
    methods = global_results(i).methods;
    if isempty(methods), continue; end
    
    % 打印第一行带 Case Name
    fprintf('%-40s | %-15s | %-15.4f | %-15.4f | %-15.2f | %-15.4f | %-15.4f\n', c_name, methods(1).name, methods(1).avg_diff, methods(1).avg_mae_mm, methods(1).avg_mre * 100, methods(1).avg_mae, methods(1).avg_time);
    
    % 打印后续行 (Case Name留空)
    for j = 2:length(methods)
        fprintf('%-40s | %-15s | %-15.4f | %-15.4f | %-15.2f | %-15.4f | %-15.4f\n', '', methods(j).name, methods(j).avg_diff, methods(j).avg_mae_mm, methods(j).avg_mre * 100, methods(j).avg_mae, methods(j).avg_time);
    end
    fprintf('--------------------------------------------------------------------------------------------------------------------------------------------------\n');
end




