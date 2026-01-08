function plot_truedata_insight(method_sc_map, time_vec, time_range, fig_title, save_dir, filename_base, ...
    is_plot_rawSignal_insight, is_plot_meansSearch_insight, is_plot_meansCircle_insight, is_plot_meansComparison_insight, is_use_fused_phase)
% PLOT_TRUEDATA_INSIGHT 绘制原始信号和SPR-Means方法的对比图
%
% 输入:
%   ...
%   is_plot_meansComparison_insight : 是否绘制 SPR-Means vs Means-Circle 对比图
%   method_sc_map : 包含各方法最佳子载波数据的 Map (key: method_name, value: struct(Sn, Sp, q, sc_idx))
%   time_vec      : 时间戳向量
%   time_range    : [start, end]
%   fig_title     : 图形标题前缀
%   save_dir      : 保存文件夹路径
%   filename_base : 文件名基础

    % --- 0. 配置 ---
    c_dark_blue  = [55, 103, 149] / 255;
    c_light_blue = [114, 188, 213] / 255;
    c_orange     = [231, 98, 84] / 255;
    c_gray       = [155, 142, 149] / 255;
    c_yellow     = [255, 208, 111] / 255;

    % is_plot_rawSignal_insight = 1;
    % is_plot_meansSearch_insight = 0;
    % is_plot_meansCircle_insight = 0;


    % --- 1. 数据预处理 ---
    motion_idx = find(time_vec >= time_range(1) & time_vec <= time_range(2));
    % motion_idx = find(time_vec >= 2 & time_vec <= 4.15);
    if isempty(motion_idx)
        warning('指定的时间范围内没有数据');
        return;
    end
    
    % 1.1 准备原始信号 (Raw Signal) - 优先使用 SPR-Means 的子载波
    if isKey(method_sc_map, 'SPR-Means')
        base_data = method_sc_map('SPR-Means');
    else
        keys_all = keys(method_sc_map);
        base_data = method_sc_map(keys_all{1});
    end
    
    Sn_base = base_data.Sn(motion_idx);
    Sp_base = base_data.Sp(motion_idx);

    raw_data = Sn_base;
    
    % % 计算差分信号作为 Raw Signal 展示
    % signal_ratio = Sn_base ./ Sp_base;
    % diff_phase = angle(signal_ratio);
    % raw_data = abs(Sn_base) .* exp(1i * diff_phase);
    
    title_str = sprintf('Real Raw Signal (SC%d)', base_data.sc_idx);
   

    %  准备 SPR-Search 信号
    if isKey(method_sc_map, 'SPR-Search')
        s_data = method_sc_map('SPR-Search');
        if is_use_fused_phase && isfield(s_data, 'fused_phase') && ~isempty(s_data.fused_phase)
             spr_search_data = abs(Sn_base) .* exp(1i * s_data.fused_phase);
        else
            Sn_s = s_data.Sn(motion_idx);
            if isfield(s_data, 'dynamic_ref') && ~isempty(s_data.dynamic_ref)
                dyn_ref_s = s_data.dynamic_ref(motion_idx);
                sig_cleaned_search = Sn_s .* conj(dyn_ref_s);
            else
                Sp_s = s_data.Sp(motion_idx);
                q_s = s_data.q;
                sig_cleaned_search = Sn_s - q_s * Sp_s;
                sig_cleaned_search = Sn_s .* conj(sig_cleaned_search);
            end
            spr_search_data = abs(Sn_base) .* exp(1i * angle(sig_cleaned_search));
        end
    else
        spr_search_data = zeros(size(motion_idx));
        warning('Map 中缺少 SPR-Search 数据');
    end

        %  准备 SPR-Means 信号 (原始版本)
    if isKey(method_sc_map, 'SPR-Means')
        m_data = method_sc_map('SPR-Means');
        if is_use_fused_phase && isfield(m_data, 'fused_phase') && ~isempty(m_data.fused_phase)
             spr_data = abs(Sn_base) .* exp(1i * m_data.fused_phase);
        else
            Sn_m = m_data.Sn(motion_idx);
            
            if isfield(m_data, 'dynamic_ref') && ~isempty(m_data.dynamic_ref)
                 dyn_ref_m = m_data.dynamic_ref(motion_idx);
                 sig_cleaned = Sn_m .* conj(dyn_ref_m);
            else
                 Sp_m = m_data.Sp(motion_idx);
                 q_m = m_data.q;
                 sig_cleaned = Sn_m - q_m * Sp_m;
                 sig_cleaned = Sn_m .* conj(sig_cleaned);
            end
            spr_data = abs(Sn_base) .* exp(1i * angle(sig_cleaned));
        end
    else
        spr_data = zeros(size(motion_idx));
        warning('Map 中缺少 SPR-Means 数据');
    end

    %  准备 Means-Circle 信号 (圆拟合版本)
    if isKey(method_sc_map, 'Means-Circle')
        mc_data = method_sc_map('Means-Circle');
        if is_use_fused_phase && isfield(mc_data, 'fused_phase') && ~isempty(mc_data.fused_phase)
             means_circle_data = abs(Sn_base) .* exp(1i * mc_data.fused_phase);
        else
            Sn_mc = mc_data.Sn(motion_idx);
            if isfield(mc_data, 'dynamic_ref') && ~isempty(mc_data.dynamic_ref)
                 dyn_ref_mc = mc_data.dynamic_ref(motion_idx);
                 sig_cleaned_mc = Sn_mc .* conj(dyn_ref_mc);
            else
                 Sp_mc = mc_data.Sp(motion_idx);
                 q_mc = mc_data.q;
                 sig_cleaned_mc = Sn_mc - q_mc * Sp_mc;
                 sig_cleaned_mc = Sn_mc .* conj(sig_cleaned_mc);
                 warning('Means-Circle 数据缺少 dynamic_ref，使用标准计算');
            end
            means_circle_data = abs(Sn_base) .* exp(1i * angle(sig_cleaned_mc));
        end
    else
        means_circle_data = zeros(size(motion_idx));
        % warning('Map 中缺少 Means-Circle 数据');
    end
    
    % 平滑处理 
    win_len = 150; 
    hampel_window1 = 50;
    hampel_window2 = 300;
    raw_data_hampel = hampel(real(raw_data), hampel_window1) + 1i * hampel(imag(raw_data), hampel_window1);
    % raw_data_smooth = smooth_complex(raw_data_hampel, win_len);
    % raw_data_smooth = raw_data_hampel;
    raw_data_smooth = raw_data;

    spr_data_hampel = hampel(real(spr_data), hampel_window2) + 1i * hampel(imag(spr_data), hampel_window2);
    spr_data_smooth = smooth_complex(spr_data_hampel, win_len);

    means_circle_data_hampel = hampel(real(means_circle_data), hampel_window2) + 1i * hampel(imag(means_circle_data), hampel_window2);
    means_circle_data_smooth = smooth_complex(means_circle_data_hampel, win_len);

    spr_search_data_hampel = hampel(real(spr_search_data), hampel_window2) + 1i * hampel(imag(spr_search_data), hampel_window2);
    spr_search_data_smooth = smooth_complex(spr_search_data_hampel, win_len);

    %  准备 SPR-CircleFit 信号
    if isKey(method_sc_map, 'SPR-CircleFit')
        c_data = method_sc_map('SPR-CircleFit');
        if is_use_fused_phase && isfield(c_data, 'fused_phase') && ~isempty(c_data.fused_phase)
             spr_circle_data = abs(Sn_base) .* exp(1i * c_data.fused_phase);
        else
            Sn_c = c_data.Sn(motion_idx);
            
            if isfield(c_data, 'dynamic_ref') && ~isempty(c_data.dynamic_ref)
                dyn_ref_c = c_data.dynamic_ref(motion_idx);
                sig_cleaned_circle = Sn_c .* conj(dyn_ref_c);
            else
                Sp_c = c_data.Sp(motion_idx);
                q_c = c_data.q;
                sig_cleaned_circle = Sn_c - q_c * Sp_c;
                sig_cleaned_circle = Sn_c .* conj(sig_cleaned_circle);
            end
            spr_circle_data = abs(Sn_base) .* exp(1i * angle(sig_cleaned_circle));
        end
    else
        spr_circle_data = zeros(size(motion_idx));
        warning('Map 中缺少 SPR-CircleFit 数据');
    end

    spr_circle_data_hampel = hampel(real(spr_circle_data), hampel_window2) + 1i * hampel(imag(spr_circle_data), hampel_window2);
    spr_circle_data_smooth = smooth_complex(spr_circle_data_hampel, win_len);

    % --- 2. 绘图 ---
    % 尺寸参考 Simu_rawsignal_noise.m: [100, 100, 1200, 500]
    if is_plot_rawSignal_insight == 1
        fig = figure('Name', ['Insight Trajectory: ', fig_title], ...
                     'Position', [100, 100, 600, 600], ...
                     'Color', 'w', 'Visible', 'off');
    
        % === 子图 1: Raw Signal ===
        
        hold on; grid on; axis equal; box on;
    
        % 绘制散点 
        scatter(real(raw_data_smooth), imag(raw_data_smooth), 20, c_gray, 'filled', 'MarkerFaceAlpha', 0.4);
        title(title_str, 'FontSize', 20, 'FontWeight', 'bold');
    
        % 标记原点
        plot(0, 0, '+', 'MarkerSize', 10, 'LineWidth', 1.5);
    
        % 样式设置
        set(gca, 'FontSize', 14);
        % 范围
        max_abs_raw = max(abs(raw_data));
        if max_abs_raw == 0, max_abs_raw = 1; end
        xlim([-max_abs_raw*1.1, max_abs_raw*1.1]);
        ylim([-max_abs_raw*1.1, max_abs_raw*1.1]);
        set(gca, 'XTick', -200:5:200, 'YTick', -200:5:200);
    
        % 标题 (注意距离)
        t1 = title('Real Ratio Signal', 'FontSize', 20, 'FontWeight', 'bold');
        % 增加标题距离
        t1.Units = 'normalized';
        t1.Position(2) = t1.Position(2) + 0.02; 
    
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
    
        % --- 3. 保存 ---
        if ~isempty(save_dir)
            if ~exist(save_dir, 'dir'), mkdir(save_dir); end
            save_path = fullfile(save_dir, sprintf('TrueData_Insight_%s.png', filename_base));
            saveas(fig, save_path);
            fprintf('已保存图片: %s\n', save_path);
        end
        close(fig);
    end
    % 


    % --- 4. 绘制 SPR-Means vs SPR-Search 对比图 ---
    if is_plot_meansSearch_insight == 1
        fig2 = figure('Name', ['Optimizing Signal: ', fig_title], ...
                     'Position', [100, 100, 1800, 600], ...
                     'Color', 'w', 'Visible', 'off');
    
        % === 子图 1: SPR-Means ===
        subplot(1, 2, 1);
        hold on; grid on; axis equal; box on;
    
        % 绘制背景散点
        scatter(-real(spr_data_hampel), imag(spr_data_hampel), 20, c_gray, 'filled', ...
                'MarkerFaceAlpha', 0.2);
    
        % 绘制彩色渐变轨迹
        x_trace = -real(spr_data_smooth);
        y_trace = imag(spr_data_smooth);
    
        % --- 过滤稀疏部分 (基于相邻点距离) ---
        % 计算相邻点之间的欧氏距离
        dist_vec = abs(diff(x_trace + 1i*y_trace));
        dist_vec = [dist_vec(1); dist_vec]; % 补齐长度
    
        % 平滑距离向量以减少噪点影响
        dist_smooth = smooth(dist_vec, 50); 
    
        % 设定阈值：这里取中位数的 1.5 倍作为判定稀疏的界限
        % 距离越大，说明点越稀疏（速度越快）
        dist_threshold = 1.5 * median(dist_smooth);
    
        % 生成掩码：保留距离小于阈值的点（密集部分）
        dense_mask = dist_smooth < dist_threshold;
    
        % 将稀疏部分的坐标设为 NaN，使其不被绘制
        x_trace_filtered = x_trace;
        y_trace_filtered = y_trace;
        x_trace_filtered(~dense_mask) = NaN;
        y_trace_filtered(~dense_mask) = NaN;
    
        z_trace = zeros(size(x_trace_filtered));
        col_trace = 1:length(x_trace_filtered);
    
        surface([x_trace_filtered(:), x_trace_filtered(:)], [y_trace_filtered(:), y_trace_filtered(:)], ...
                [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
                'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        colormap(gca, 'jet');
    
        % 样式设置
        set(gca, 'FontSize', 14);
    
        % 标题
        t3 = title('Real Signal H(t) by Actual K', 'FontSize', 20, 'FontWeight', 'bold');
        t3.Units = 'normalized';
        t3.Position(2) = t3.Position(2) + 0.02;
    
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
    
        % 范围
        max_abs_spr = max(abs(spr_data));
        if max_abs_spr == 0, max_abs_spr = 1; end
        xlim([-max_abs_spr * 1.1,max_abs_spr* 1.1]);
        ylim([-max_abs_spr* 1.1,max_abs_spr* 1.1]);
        % xlim([-20,20]);ylim([-20,20]);

        set(gca, 'XTick', -200:5:200, 'YTick', -200:5:200);
    
        % === 子图 2: SPR-Search ===
        subplot(1, 2, 2);
        hold on; grid on; axis equal; box on;
    
        % 绘制背景散点
        scatter(-real(spr_search_data_hampel), imag(spr_search_data_hampel), 20, c_gray, 'filled', ...
                'MarkerFaceAlpha', 0.1);
    
        % 绘制彩色渐变轨迹
        x_trace = -real(spr_search_data_smooth);
        y_trace = imag(spr_search_data_smooth);
        z_trace = zeros(size(x_trace));
        col_trace = 1:length(x_trace);
        surface([x_trace(:), x_trace(:)], [y_trace(:), y_trace(:)], ...
                [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
                'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        colormap(gca, 'jet');
    
        % 样式设置
        set(gca, 'FontSize', 14);
    
        % 标题
        t4 = title('Real Signal H(t) by Optimized K', 'FontSize', 20, 'FontWeight', 'bold');
        t4.Units = 'normalized';
        t4.Position(2) = t4.Position(2) + 0.02;
    
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
    
        % 范围
        max_abs_search = max(abs(spr_search_data));
        if max_abs_search == 0, max_abs_search = 1; end
        xlim([-max_abs_search*1.1, max_abs_search*1.1]);
        ylim([-max_abs_search*1.1, max_abs_search*1.1]);
        set(gca, 'XTick', -200:5:200, 'YTick', -200:5:200);
    
        % --- 4.3 保存第二张图 ---
        if ~isempty(save_dir)
            save_path2 = fullfile(save_dir, sprintf('NewSignal_OptimizedSignal_%s.png', filename_base));
            saveas(fig2, save_path2);
            fprintf('已保存图片: %s\n', save_path2);
        end
        close(fig2);
    end

    if is_plot_meansCircle_insight == 1
        % --- 5. 绘制 SPR-Means vs SPR-CircleFit 对比图 ---
        fig3 = figure('Name', ['CircleFit Signal: ', fig_title], ...
                     'Position', [100, 100, 1600, 600], ...
                     'Color', 'w', 'Visible', 'off');
    
        % === 子图 1: SPR-Means (保持一致) ===
        subplot(1, 2, 1);
        hold on; grid on; axis equal; box on;
        
        scatter(-real(spr_data_hampel), imag(spr_data_hampel), 20, c_gray, 'filled', ...
                'MarkerFaceAlpha', 0.2);
                
        x_trace = -real(spr_data_smooth);
        y_trace = imag(spr_data_smooth);
        z_trace = zeros(size(x_trace));
        col_trace = 1:length(x_trace);
        
        % % --- 过滤稀疏部分 (复用之前的逻辑) ---
        % dist_vec = abs(diff(x_trace + 1i*y_trace));
        % dist_vec = [dist_vec(1); dist_vec];
        % dist_smooth = smooth(dist_vec, 50); 
        % dist_threshold = 2 * median(dist_smooth);
        % dense_mask = dist_smooth < dist_threshold;
        % 
        % x_trace_filtered = x_trace;
        % y_trace_filtered = y_trace;
        % x_trace_filtered(~dense_mask) = NaN;
        % y_trace_filtered(~dense_mask) = NaN;
        % 
        % z_trace = zeros(size(x_trace_filtered));
        % col_trace = 1:length(x_trace_filtered);
        
        % surface([x_trace_filtered(:), x_trace_filtered(:)], [y_trace_filtered(:), y_trace_filtered(:)], ...
        %         [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
        %         'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        % colormap(gca, 'jet');
        surface([x_trace(:), x_trace(:)], [y_trace(:), y_trace(:)], ...
            [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
            'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        colormap(gca, 'jet');
        plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 1.5);
        
        set(gca, 'FontSize', 14);
        title('Real Signal H(t) by Actual K', 'FontSize', 20, 'FontWeight', 'bold');
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
        
        max_abs_spr = max(abs(spr_data));
        if max_abs_spr == 0, max_abs_spr = 1; end
        xlim([-max_abs_spr * 1.1, max_abs_spr * 1.1]);
        ylim([-max_abs_spr * 1.1, max_abs_spr * 1.1]);
        % xlim([-20,20]);ylim([-20,20]);
        
        set(gca, 'XTick', -300:10:300, 'YTick', -300:10:300);
    
        % === 子图 2: SPR-CircleFit ===
        subplot(1, 2, 2);
        hold on; grid on; axis equal; box on;
        
        scatter(-real(spr_circle_data_hampel), imag(spr_circle_data_hampel), 20, c_gray, 'filled', ...
                'MarkerFaceAlpha', 0.4);
        plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 1.5);

        x_trace = -real(spr_circle_data_smooth);
        y_trace = imag(spr_circle_data_smooth);
        z_trace = zeros(size(x_trace));
        col_trace = 1:length(x_trace);
        
        surface([x_trace(:), x_trace(:)], [y_trace(:), y_trace(:)], ...
                [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
                'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        colormap(gca, 'jet'); 
                
        set(gca, 'FontSize', 14);
        title('Real Signal H(t) by CircleFit', 'FontSize', 20, 'FontWeight', 'bold');
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
        
        max_abs_circle = max(abs(spr_circle_data));
        if max_abs_circle == 0, max_abs_circle = 1; end
        xlim([-max_abs_circle*1.1, max_abs_circle*1.1]);
        ylim([-max_abs_circle*1.1, max_abs_circle*1.1]);
        set(gca, 'XTick', -200:5:200, 'YTick', -200:5:200);
    
        % --- 保存第三张图 ---
        if ~isempty(save_dir)
            save_path3 = fullfile(save_dir, sprintf('Means_vs_CircleFit_%s.png', filename_base));
            saveas(fig3, save_path3);
            fprintf('已保存图片: %s\n', save_path3);
        end
        % close(fig3);
    end
    if is_plot_meansComparison_insight == 1
        % --- 6. 绘制 SPR-Means vs Means-Circle 对比图 ---
        fig4 = figure('Name', ['Means Comparison: ', fig_title], ...
                     'Position', [100, 100, 1800, 600], ...
                     'Color', 'w', 'Visible', 'off');
    
        % === 子图 1: SPR-Means (Legacy) ===
        subplot(1, 2, 1);
        hold on; grid on; axis equal; box on;
        
        scatter(-real(spr_data_hampel), imag(spr_data_hampel), 20, c_gray, 'filled', ...
                'MarkerFaceAlpha', 0.2);
                
        x_trace = -real(spr_data_smooth);
        y_trace = imag(spr_data_smooth);
        z_trace = zeros(size(x_trace));
        col_trace = 1:length(x_trace);
        
        surface([x_trace(:), x_trace(:)], [y_trace(:), y_trace(:)], ...
                [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
                'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        colormap(gca, 'jet');
        plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 1.5);
        
        set(gca, 'FontSize', 14);
        title('Real Signal H(t) by Actual K', 'FontSize', 20, 'FontWeight', 'bold');
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
        
        max_abs_spr = max(abs(spr_data));
        if max_abs_spr == 0, max_abs_spr = 1; end
        xlim([-max_abs_spr * 1.1, max_abs_spr * 1.1]);
        ylim([-max_abs_spr * 1.1, max_abs_spr * 1.1]);
        set(gca, 'XTick', -300:10:300, 'YTick', -300:10:300);
    
        % === 子图 2: Means-Circle (Improved) ===
        subplot(1, 2, 2);
        hold on; grid on; axis equal; box on;
        
        scatter(-real(means_circle_data_hampel), imag(means_circle_data_hampel), 20, c_gray, 'filled', ...
                'MarkerFaceAlpha', 0.2);
        plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 1.5);
        
        x_trace = -real(means_circle_data_smooth);
        y_trace = imag(means_circle_data_smooth);
        z_trace = zeros(size(x_trace));
        col_trace = 1:length(x_trace);
        
        surface([x_trace(:), x_trace(:)], [y_trace(:), y_trace(:)], ...
                [z_trace(:), z_trace(:)], [col_trace(:), col_trace(:)], ...
                'FaceColor', 'no', 'EdgeColor', 'interp', 'LineWidth', 3);
        colormap(gca, 'jet');
        
        set(gca, 'FontSize', 14);
        title('Real Signal H(t) by Means-Circle', 'FontSize', 20, 'FontWeight', 'bold');
        xlabel('In-Phase (I)', 'FontSize', 18);
        ylabel('Quadrature (Q)', 'FontSize', 18);
        
        max_abs_mc = max(abs(means_circle_data));
        if max_abs_mc == 0, max_abs_mc = 1; end
        xlim([-max_abs_mc*1.1, max_abs_mc*1.1]);
        ylim([-max_abs_mc*1.1, max_abs_mc*1.1]);
        set(gca, 'XTick', -200:5:200, 'YTick', -200:5:200);
        
        % --- 保存第四张图 ---
        if ~isempty(save_dir)
            save_path4 = fullfile(save_dir, sprintf('Means_vs_MeansCircle_%s.png', filename_base));
            saveas(fig4, save_path4);
            fprintf('已保存图片: %s\n', save_path4);
        end
        close(fig4);
    end
end

function out = smooth_complex(in, win)
    r = smooth(real(in), win);
    i = smooth(imag(in), win);
    out = r + 1j*i;
end
