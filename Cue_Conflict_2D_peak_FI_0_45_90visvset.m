% This function is for VPS_fisher information(0:45:360).
% FilePath='Z:\Users\WangRong\VPS\12Fisher Information\example\';
FilePath='Z:\Users\For_Sun\both\';
% FilePath='Z:\Users\WangRong\VPS\3peak数据\vest only\';
% FilePath='Z:\Users\WangRong\VPS\3peak数据\vis only\';
% FilePath='Z:\Users\WangRong\VPS\3peak数据\not tuned\';

OutputPath = 'Z:\Users\For_Sun\Results_FI\';  
% OutputPath = 'Z:\Users\WangRong\VPS\11Fisher Information\vest only\';
% OutputPath = 'Z:\Users\WangRong\VPS\11Fisher Information\vis only\'; 
% OutputPath = 'Z:\Users\WangRong\VPS\11Fisher Information\not tuned\';
% OutputPath = 'Z:\Users\WangRong\VPS\11Fisher Information\example\'; % 你要保存结果的文件夹
% ===================== VPS_FI (适配 9x9/1x9/9x1 数据) =====================
%这段代码计算FI的部分，conflict的取值要一直记住vest x vis，行列不要弄混，后面vis锚定和vest锚定就是反了，行列弄反了！！
if ~exist(OutputPath, 'dir')
    mkdir(OutputPath);
end

Files=dir(FilePath);
for nn= 3:size(Files,1)
    if Files(nn).name(end-2:end)=='mat'
        load([FilePath Files(nn).name]);
        clear name;name=Files(nn).name(1:end-4);
        clear CellName; CellName=Files(nn).name(1:end-9);
        %CellName=CueConflict2D_peak.Conflict_2Dcue.CellName;

        % 加载包含 azimuth 信息的文件
        % load('Z:\Users\WangRong\VPS\2ds分类\VPS_cueconflict_ds.mat');

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % 提取变量
        resp_conflict_peak    = CueConflict2D_peak.resp_time_conflict_mean; % [reps × vis × cells]
        resp_conflict_ste_peak= CueConflict2D_peak.resp_ste_conflict_time;
        resp_vis_peak1= CueConflict2D_peak.resp_time_vis_mean;
        resp_vis_ste_pea1k= CueConflict2D_peak.resp_ste_time_vis;
        resp_vest_peak1= CueConflict2D_peak.resp_time_vest_mean;
        resp_vest_ste_peak1= CueConflict2D_peak.resp_ste_time_vest;
        unique_azimuth_vis    = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_vis;
        unique_azimuth_moog   = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_moog;
        % data = resp_conflict_peak;
        
        % ===== 去掉闭合点，保留原始 8 点 =====
        resp_conflict_peak     = resp_conflict_peak(1:end-1, 1:end-1);   % 9x9 -> 8x8
        resp_conflict_ste_peak = resp_conflict_ste_peak(1:end-1, 1:end-1);
        
        resp_vis_peak1         = resp_vis_peak1(1:end-1);                % 1x9 -> 1x8
        resp_vis_ste_pea1k     = resp_vis_ste_pea1k(1:end-1);
        
        resp_vest_peak1        = resp_vest_peak1(1:end-1)';              % 9x1 -> 1x8
        resp_vest_ste_peak1    = resp_vest_ste_peak1(1:end-1)';          % ← 建议也转成行
        
        unique_azimuth_vis     = unique_azimuth_vis(:).';                 % 1x8
        unique_azimuth_moog    = unique_azimuth_moog(:).';                % 1x8
        
        % ✅ 现在再赋值 data/ste，确保就是 8x8
        data = resp_conflict_peak;            % 8x8
        ste  = resp_conflict_ste_peak;        % 8x8（若原本无STE可置空）
        
    
        % ……（下面“确保角度数组存在”这块保持即可，但不要覆盖成9点）
        % 如果你确信 ds.mat 里这两个就是 1x8，可以保留；若担心被覆盖回9点，可直接删掉那段重复赋值。


        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      %% --- 确保角度数组存在（从结构里取，取不到就用 0:45:315） ---
        if exist('CueConflict2D_peak','var') && isfield(CueConflict2D_peak,'Conflict_2Dcue')
            unique_azimuth_vis  = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_vis(:).';
            unique_azimuth_moog = CueConflict2D_peak.Conflict_2Dcue.unique_azimuth_moog(:).';
        else
            unique_azimuth_vis  = 0:45:315;
            unique_azimuth_moog = 0:45:315;
        end
        
        % data 期望是 8×8（行=vest，列=vis）；ste 同型可选
        % ste = [];
        % if isfield(CueConflict2D_peak,'resp_ste_conflict_time')
        %     ste = CueConflict2D_peak.resp_ste_conflict_time;
        % end
        
        % 定义 δ- / δ+ 角度集合
        delta_minus = [0 45 315];               % δ⁻
        delta_plus  = [90 135 180 225 270];     % δ⁺
        
        % 小工具：按 360° 环绕匹配索引（避免 315/-45 不一致）
        findIdx = @(angles, a) find(mod(angles,360)==mod(a,360), 1, 'first');
        
        %% -------- 视觉锚定：new_resp_vis_comb（8 行 = 3+5）--------
        new_resp_vis_comb     = nan(8,8);
        new_resp_vis_comb_ste = nan(8,8);
        row = 1;
        
        for a = [delta_minus, delta_plus]      % 依次 0,45,315,90,135,180,225,270
            j = findIdx(unique_azimuth_vis, a);    % 列索引（vis 角度）
            if ~isempty(j)
                % data(:, j) 是 8×1（8 个 vest 角度在该 vis 下的响应），转行变 1×8
                new_resp_vis_comb(row, :) = data(:, j).';
                if ~isempty(ste)
                    new_resp_vis_comb_ste(row, :) = ste(:, j).';
                end
            end
            row = row + 1;
        end
        
        %% -------- 前庭锚定：new_resp_vest_comb（8 行 = 3+5）--------
        new_resp_vest_comb     = nan(8,8);
        new_resp_vest_comb_ste = nan(8,8);
        row = 1;
        
        for a = [delta_minus, delta_plus]      % 依次 0,45,315,90,135,180,225,270
            i = findIdx(unique_azimuth_moog, a);   % 行索引（vest 角度）
            if ~isempty(i)
                % data(i, :) 是 1×8（8 个 vis 角度在该 vest 下的响应）
                new_resp_vest_comb(:,row) = data(:,i);
                if ~isempty(ste)
                    new_resp_vest_comb_ste(:,row) = ste(:,i);
                end
            end
            row = row + 1;
        end
        
        %% -------- 合并成 16 行（先视觉 8 行，再前庭 8 行）--------
        new_resp_comb     = [new_resp_vis_comb;     new_resp_vest_comb];      % 16×8
        new_resp_comb_ste = [new_resp_vis_comb_ste; new_resp_vest_comb_ste];  % 16×8
        
        %% （可选）首尾闭合，得到 16×9，便于后续样条/循环绘图
        new_resp_comb_circ     = [new_resp_comb     , new_resp_comb(:,1)];
        new_resp_comb_ste_circ = [new_resp_comb_ste , new_resp_comb_ste(:,1)];
        
        % 简单自检：确保变量已生成
        assert(exist('new_resp_comb','var')==1, 'new_resp_comb 未生成，请检查数据维度或角度索引。');
  
        % 原始角度
        angles = 0:45:315;   % [0 45 90 135 180 225 270 315]
        
        % 计算 Δ 矩阵 (8x8)
        DeltaMat = nan(8,8);
        for i = 1:8
            for j = 1:8
                DeltaMat(i,j) = mod(angles(j) - angles(i), 360);
            end
        end
        
        % 目标 delta 顺序
        delta = [0 45 315 90 135 180 225 270];
        
        % 初始化新的响应矩阵
        resp_conflict_delta = nan(8, numel(delta));
        
        for k = 1:numel(delta)
            d = delta(k);
        
            % 找到所有 Δ=目标角度的元素
            mask = (DeltaMat == d);
        
            % 从原矩阵里取出来
            vals = resp_conflict_peak(mask);
        
            % 注意：这里 Δ 对应的 (vest,vis) 不止一个组合，
            % 你可以选择平均 or 最大值 or 保持全展开
            resp_conflict_delta(:,k) = vals(:);  % 如果正好每列有8个点
        end



%% -------- 构造 vest-anchored 的 Δ 调谐矩阵，用于 linear model --------
% 原始 8 个 heading 角度（和 resp_vest_peak1 / resp_vis_peak1 顺序一致）
angles = 0:45:315;                    % [0 45 90 135 180 225 270 315]

% 你关心的 Δ 顺序
delta  = [0 45 315 90 135 180 225 270];

% 按 “行 = vest heading, 列 = Δ” 建立矩阵
resp_conflict_delta_vest = nan(numel(angles), numel(delta));

% 小工具：在 unique_azimuth_* 里找对应角度的索引
findIdx = @(angles_array, a) find(mod(angles_array,360)==mod(a,360), 1, 'first');

for k = 1:numel(delta)
    d = delta(k);   % 当前 Δ
    
    for m = 1:numel(angles)
        vest_angle = angles(m);              % 这一行对应的 vestibular heading
        vis_angle  = mod(vest_angle + d, 360);  % Δ = vis - vest → vis = vest + Δ
        
        % 在 8×8 冲突矩阵里找到对应的 (vest, vis) 位置
        i = findIdx(unique_azimuth_moog, vest_angle);   % 行索引（vest）
        j = findIdx(unique_azimuth_vis,  vis_angle);    % 列索引（vis）
        
        if ~isempty(i) && ~isempty(j)
            resp_conflict_delta_vest(m,k) = resp_conflict_peak(i,j);
        else
            resp_conflict_delta_vest(m,k) = NaN;  % 找不到就先设 NaN，后续可以选择跳过
        end
    end
end

% （如果你想确保没有 NaN，可以后面加一个检查）
% assert(all(~isnan(resp_conflict_delta_vest(:))), '有某些 Δ 组合在 resp_conflict_peak 中找不到对应元素');

%%%%%% linear model

% 1) 单模态调谐变成列向量 + 闭合
resp_vest_peak1 = resp_vest_peak1(:);         % 8×1
resp_vis_peak1  = resp_vis_peak1(:);          % 8×1

resp_vest_circ  = [resp_vest_peak1; resp_vest_peak1(1)];  % 9×1
resp_vis_circ   = [resp_vis_peak1;  resp_vis_peak1(1)];   % 9×1

% 2) 对每个 Δ 拟合一对权重
nDelta        = size(resp_conflict_delta_vest, 2);
weights_delta = nan(nDelta, 3);   % [b0, w_vest, w_vis]
R2_delta      = nan(nDelta, 1);

for i = 1:nDelta
    resp_col      = resp_conflict_delta_vest(:, i);   % 8×1
    resp_col_circ = [resp_col; resp_col(1)];          % 9×1

    [~, r2, w] = Model_lin_2D(resp_col_circ, resp_vest_circ, resp_vis_circ);

    weights_delta(i,:) = w;
    R2_delta(i)        = r2;
end

weight_delta_vest = weights_delta(:,2);
weight_delta_vis  = weights_delta(:,3);



                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% =======================
        % 通用坐标
        % =======================
        moog_f1 = -180:45:180;          % 离散 9 点（-180:45:180）
        scale = 1;
        fitting_angle = -180:scale:180; % 连续 361 点
        
        %% =======================
        % ===== VIS 组：对齐 + 拟合 + 平滑 + FI（含边缘裁剪）=====
        % 输入：new_resp_vis_comb(8×8), new_resp_vis_comb_ste(8×8)
        % 输出：resp_vis_peak(8×9)、smoothed_vis(8×361)、dJ_vis(8×361)、FI_vis_mean(8×1)
        % =======================
        % 1) 在 8 列上找峰并对齐到第 5 列
        [vis_max, vis_idx] = max(new_resp_vis_comb, [], 2);
        resp_vis_peak_8     = nan(8,8);
        resp_vis_peak_ste_8 = nan(8,8);
        
        for r = 1:8
            % 峰值对齐到第 5 列
            tmp = circshift(new_resp_vis_comb(r,:), [0, 5 - vis_idx(r)]);
            tmp(5) = vis_max(r);
            resp_vis_peak_8(r,:) = tmp;
        
            % STE 同样平移（不强制改第 5 列）
            tmp_ste = circshift(new_resp_vis_comb_ste(r,:), [0, 5 - vis_idx(r)]);
            resp_vis_peak_ste_8(r,:) = tmp_ste;
        end
        
        % 2) 闭合：第 9 列 = 第 1 列（首尾相等）
        resp_vis_peak     = [resp_vis_peak_8,     resp_vis_peak_8(:,1)];      % 8×9
        resp_vis_peak_ste = [resp_vis_peak_ste_8, resp_vis_peak_ste_8(:,1)];  % 8×9
        
        % 3) 样条 + 高斯平滑 + FI（含边缘裁剪）
        smoothed_vis = nan(8, numel(fitting_angle));
        dJ_vis       = nan(8, numel(fitting_angle));
        FI_vis_mean  = nan(8,1);
        FI_vis_ste   = nan(8,1);
        
        % 角度索引区间（对应 fitting_angle = -180:1:180）
        core_idx = 91:271;      % -90° ~ +90°
        edge_lo  = 1:90;        % -180° ~ -91°
        edge_hi  = 272:361;     % +91°  ~ +180°
        
        for r = 1:8
            resp_fit = spline(moog_f1, resp_vis_peak(r,:), fitting_angle);
            resp_fit(resp_fit < 0.5) = 0.5;
        
            sigma   = 10;
            gfilter = exp(-(fitting_angle.^2)/(2*sigma^2));
            gfilter = gfilter / sum(gfilter);
        
            ext = [resp_fit(end-180+1:end), resp_fit, resp_fit(1:180)];
            smoothed_ext     = conv(ext, gfilter, 'same');
            smoothed_vis(r,:)= smoothed_ext(181:541);
        
            deriv     = gradient(smoothed_vis(r,:)) * 180/pi;
            dJ_vis(r,:) = deriv.^2 ./ resp_fit;
        
            % —— 边缘裁剪：用中心区最大值稳定两端 —— %
            max_d = max(dJ_vis(r, core_idx));
            thr   = 2 * max_d;
        
            over_lo = dJ_vis(r, edge_lo) > thr;
            over_hi = dJ_vis(r, edge_hi) > thr;
            dJ_vis(r, edge_lo(over_lo)) = max_d;
            dJ_vis(r, edge_hi(over_hi)) = max_d;
        
            % 统计
            FI_vis_mean(r) = mean(dJ_vis(r,:));
            FI_vis_ste(r)  = std(dJ_vis(r,:)) / sqrt(numel(fitting_angle));
        end
        
        
        %% =======================
        % ===== VEST 组：对齐 + 拟合 + 平滑 + FI（含边缘裁剪）=====
        % 输入：new_resp_vest_comb(8×8), new_resp_vest_comb_ste(8×8)
        % 输出：resp_vest_peak(8×9)、smoothed_vest(8×361)、dJ_vest(8×361)、FI_vest_mean(8×1)
        % =======================
        % 1) 在 8 列上找峰并对齐到第 5 列
        [vest_max, vest_idx] = max(new_resp_vest_comb, [], 2);
        resp_vest_peak_8     = nan(8,8);
        resp_vest_peak_ste_8 = nan(8,8);
        
        for r = 1:8
            tmp = circshift(new_resp_vest_comb(r,:), [0, 5 - vest_idx(r)]);
            tmp(5) = vest_max(r);
            resp_vest_peak_8(r,:) = tmp;
        
            tmp_ste = circshift(new_resp_vest_comb_ste(r,:), [0, 5 - vest_idx(r)]);
            resp_vest_peak_ste_8(r,:) = tmp_ste;
        end
        
        % 2) 闭合：第 9 列 = 第 1 列
        resp_vest_peak     = [resp_vest_peak_8,     resp_vest_peak_8(:,1)];      % 8×9
        resp_vest_peak_ste = [resp_vest_peak_ste_8, resp_vest_peak_ste_8(:,1)];  % 8×9
        
        % 3) 样条 + 高斯平滑 + FI（含边缘裁剪）
        smoothed_vest = nan(8, numel(fitting_angle));
        dJ_vest       = nan(8, numel(fitting_angle));
        FI_vest_mean  = nan(8,1);
        FI_vest_ste   = nan(8,1);
        
        for r = 1:8
            resp_fit = spline(moog_f1, resp_vest_peak(r,:), fitting_angle);
            resp_fit(resp_fit < 0.5) = 0.5;
        
            sigma   = 10;
            gfilter = exp(-(fitting_angle.^2)/(2*sigma^2));
            gfilter = gfilter / sum(gfilter);
        
            ext = [resp_fit(end-180+1:end), resp_fit, resp_fit(1:180)];
            smoothed_ext      = conv(ext, gfilter, 'same');
            smoothed_vest(r,:)= smoothed_ext(181:541);
        
            deriv      = gradient(smoothed_vest(r,:)) * 180/pi;
            dJ_vest(r,:) = deriv.^2 ./ resp_fit;
        
            % —— 边缘裁剪：用中心区最大值稳定两端 —— %
            max_d = max(dJ_vest(r, core_idx));
            thr   = 2 * max_d;
        
            over_lo = dJ_vest(r, edge_lo) > thr;
            over_hi = dJ_vest(r, edge_hi) > thr;
            dJ_vest(r, edge_lo(over_lo)) = max_d;
            dJ_vest(r, edge_hi(over_hi)) = max_d;
        
            % 统计
            FI_vest_mean(r) = mean(dJ_vest(r,:));
            FI_vest_ste(r)  = std(dJ_vest(r,:)) / sqrt(numel(fitting_angle));
        end


                    %% =============== 颜色 & 标签 & 横轴 ===============
        cmap_vis  = lines(8);
        cmap_vest = lines(8);
        
        legend_vis = {'\delta^-视 0°','\delta^-视 45°','\delta^-视 315°', ...
                      '\delta^+视 90°','\delta^+视 135°','\delta^+视 180°','\delta^+视 225°','\delta^+视 270°'};
        legend_vst = {'\delta^-前 0°','\delta^-前 45°','\delta^-前 315°', ...
                      '\delta^+前 90°','\delta^+前 135°','\delta^+前 180°','\delta^+前 225°','\delta^+前 270°'};
        
        x_vis  = unique_azimuth_moog(:).';
        x_vest = unique_azimuth_vis(:).';
        x_aligned = -180:45:180;
        
        assert(size(new_resp_vis_comb,2)==numel(x_vis),  'VIS raw列数应为8，与x_vis一致');
        assert(size(new_resp_vest_comb,2)==numel(x_vest),'VEST raw列数应为8，与x_vest一致');
        assert(size(resp_vis_peak,2)==numel(x_aligned)   ,'VIS aligned列数应为9，与x_aligned一致');
        assert(size(resp_vest_peak,2)==numel(x_aligned)  ,'VEST aligned列数应为9，与x_aligned一致');
        
        %% =============== 总览：2×4 子图（上 VIS，下 VEST） ===============
        figAll = figure(300); clf(figAll);
        set(figAll,'Position',[50 50 1600 800],'Name',[CellName '  VIS(top) & VEST(bottom) overview']);
        
        % ---- raw 曲线闭合（9列）----
        new_resp_vis_comb_circ      = [new_resp_vis_comb,      new_resp_vis_comb(:,1)];
        new_resp_vis_comb_ste_circ  = [new_resp_vis_comb_ste,  new_resp_vis_comb_ste(:,1)];
        new_resp_vest_comb_circ     = [new_resp_vest_comb,     new_resp_vest_comb(:,1)];
        new_resp_vest_comb_ste_circ = [new_resp_vest_comb_ste, new_resp_vest_comb_ste(:,1)];
        
        x_raw9     = -180:45:180;    % 数据位置仍是 -180:45:180
        x_aligned9 = -180:45:180;
        
        % ★ 仅改标签为 0..360（不改变数据与tick位置）
        xt  = -180:45:180;
        lbl = xt + 180;    % 0..360
        lbl(end) = 360;    % 最后一格显示 360
        
        %% --- VIS row ---
        ax1 = subplot(2,4,1);
        set(ax1,'PositionConstraint','innerposition');
        pos1 = get(ax1,'Position'); hold(ax1,'on');
        for i=1:8
            errorbar(ax1, x_raw9, new_resp_vis_comb_circ(i,:), new_resp_vis_comb_ste_circ(i,:), ...
                     '-o','LineWidth',1.0,'Color',cmap_vis(i,:));
        end
        set(ax1,'XLim',[-180 180],'XTick',xt,'XTickLabel',string(lbl));   % ★ 关键：0..360 标签
        title(ax1,'VIS Tuning (raw)'); xlabel(ax1,'\Delta Heading (deg)'); ylabel(ax1,'Firing rate (spks/s)');
        legend(ax1, legend_vis,'Location','westoutside'); legend(ax1,'boxoff');
        set(ax1,'Position',pos1);
        
        subplot(2,4,2);
        for i=1:8
            errorbar(x_aligned, resp_vis_peak(i,:), resp_vis_peak_ste(i,:), ...
                     '-o','LineWidth',1.0,'Color',cmap_vis(i,:)); hold on;
        end
        set(gca,'XTick',-180:90:180);
        title('VIS Tuning (aligned to peak)'); xlabel('\Delta Heading (deg)'); ylabel('Firing rate (spks/s)');
        
        subplot(2,4,3);
        for i=1:8
            plot(fitting_angle, smoothed_vis(i,:), '-', 'LineWidth',1.0, 'Color',cmap_vis(i,:)); hold on;
        end
        set(gca,'XTick',-180:90:180);
        title('VIS Tuning (fitting)'); xlabel('\Delta Reference heading (deg)'); ylabel('Firing rate (spks/s)');
        
        subplot(2,4,4);
        for i=1:8
            plot(fitting_angle, dJ_vis(i,:), '-', 'LineWidth',1.0, 'Color',cmap_vis(i,:)); hold on;
        end
        set(gca,'XTick',-180:90:180);
        title('VIS Fisher information'); xlabel('\Delta Pref.VestFOE (deg)'); ylabel('Fisher information');
        
        %% --- VEST row ---
        ax5 = subplot(2,4,5);
        set(ax5,'PositionConstraint','innerposition');
        pos5 = get(ax5,'Position'); hold(ax5,'on');
        for i=1:8
            errorbar(ax5, x_raw9, new_resp_vest_comb_circ(i,:), new_resp_vest_comb_ste_circ(i,:), ...
                     '-o','LineWidth',1.0,'Color',cmap_vest(i,:));
        end
        set(ax5,'XLim',[-180 180],'XTick',xt,'XTickLabel',string(lbl));   % ★ 关键：0..360 标签
        title(ax5,'VEST Tuning (raw)'); xlabel(ax5,'\Delta Heading (deg)'); ylabel(ax5,'Firing rate (spks/s)');
        legend(ax5, legend_vst,'Location','westoutside'); legend(ax5,'boxoff');
        set(ax5,'Position',pos5);
        
        subplot(2,4,6);
        for i=1:8
            errorbar(x_aligned, resp_vest_peak(i,:), resp_vest_peak_ste(i,:), ...
                     '-o','LineWidth',1.0,'Color',cmap_vest(i,:)); hold on;
        end
        set(gca,'XTick',-180:90:180);
        title('VEST Tuning (aligned to peak)'); xlabel('\Delta Heading (deg)'); ylabel('Firing rate (spks/s)');
        
        subplot(2,4,7);
        for i=1:8
            plot(fitting_angle, smoothed_vest(i,:), '-', 'LineWidth',1.0, 'Color',cmap_vest(i,:)); hold on;
        end
        set(gca,'XTick',-180:90:180);
        title('VEST Tuning (fitting)'); xlabel('\Delta Reference heading (deg)'); ylabel('Firing rate (spks/s)');
        
        subplot(2,4,8);
        for i=1:8
            plot(fitting_angle, dJ_vest(i,:), '-', 'LineWidth',1.0, 'Color',cmap_vest(i,:)); hold on;
        end
        set(gca,'XTick',-180:90:180);
        title('VEST Fisher information'); xlabel('\Delta Pref.VestFOE (deg)'); ylabel('Fisher information');
        
        % 保存图
        saveas(figAll, fullfile(OutputPath, [CellName '_overview_VIS_top_VEST_bottom.png']));

        
        %% =======================
        % ===== 分开保存（单 cell + 跨 cell 汇总）=====
        % =======================
        clear CueConflict2D_peak_FI;
        
        % ====== 将 VIS 的每个角度单独拆开保存 ======
for k = 1:8
    CueConflict2D_peak_FI.vis.by_angle(k).angle         = legend_vis{k};  % 或者直接写角度数
    CueConflict2D_peak_FI.vis.by_angle(k).raw_mean      = new_resp_vis_comb(k,:);     % 1×8
    CueConflict2D_peak_FI.vis.by_angle(k).raw_ste       = new_resp_vis_comb_ste(k,:); % 1×8
    CueConflict2D_peak_FI.vis.by_angle(k).aligned_mean  = resp_vis_peak(k,:);         % 1×9
    CueConflict2D_peak_FI.vis.by_angle(k).aligned_ste   = resp_vis_peak_ste(k,:);     % 1×9
    CueConflict2D_peak_FI.vis.by_angle(k).fit_smoothed  = smoothed_vis(k,:);          % 1×361
    CueConflict2D_peak_FI.vis.by_angle(k).FI_curve      = dJ_vis(k,:);                % 1×361
    CueConflict2D_peak_FI.vis.by_angle(k).FI_mean       = FI_vis_mean(k);             % scalar
    CueConflict2D_peak_FI.vis.by_angle(k).FI_mean_ste   = FI_vis_ste(k);              % scalar
end

% ====== 将 VEST 的每个角度单独拆开保存 ======
for k = 1:8
    CueConflict2D_peak_FI.vest.by_angle(k).angle        = legend_vst{k};
    CueConflict2D_peak_FI.vest.by_angle(k).raw_mean     = new_resp_vest_comb(k,:);     
    CueConflict2D_peak_FI.vest.by_angle(k).raw_ste      = new_resp_vest_comb_ste(k,:);
    CueConflict2D_peak_FI.vest.by_angle(k).aligned_mean = resp_vest_peak(k,:);         
    CueConflict2D_peak_FI.vest.by_angle(k).aligned_ste  = resp_vest_peak_ste(k,:);     
    CueConflict2D_peak_FI.vest.by_angle(k).fit_smoothed = smoothed_vest(k,:);          
    CueConflict2D_peak_FI.vest.by_angle(k).FI_curve     = dJ_vest(k,:);                
    CueConflict2D_peak_FI.vest.by_angle(k).FI_mean      = FI_vest_mean(k);             
    CueConflict2D_peak_FI.vest.by_angle(k).FI_mean_ste  = FI_vest_ste(k);              
end

        CueConflict2D_peak_FI.name = CellName;
        CueConflict2D_peak_FI.src  = CueConflict2D_peak;
        
        CueConflict2D_peak_FI.vis.raw_mean      = new_resp_vis_comb;        % 8×8
        CueConflict2D_peak_FI.vis.raw_ste       = new_resp_vis_comb_ste;    % 8×8
        CueConflict2D_peak_FI.vis.aligned_mean  = resp_vis_peak;            % 8×9
        CueConflict2D_peak_FI.vis.aligned_ste   = resp_vis_peak_ste;        % 8×9
        CueConflict2D_peak_FI.vis.fit_smoothed  = smoothed_vis;             % 8×361
        CueConflict2D_peak_FI.vis.FI_curve      = dJ_vis;                   % 8×361
        CueConflict2D_peak_FI.vis.FI_mean       = FI_vis_mean(:);           % 8×1
        CueConflict2D_peak_FI.vis.FI_mean_ste   = FI_vis_ste(:);            % 8×1
        
        CueConflict2D_peak_FI.vest.raw_mean     = new_resp_vest_comb;       % 8×8
        CueConflict2D_peak_FI.vest.raw_ste      = new_resp_vest_comb_ste;   % 8×8
        CueConflict2D_peak_FI.vest.aligned_mean = resp_vest_peak;           % 8×9
        CueConflict2D_peak_FI.vest.aligned_ste  = resp_vest_peak_ste;       % 8×9
        CueConflict2D_peak_FI.vest.fit_smoothed = smoothed_vest;            % 8×361
        CueConflict2D_peak_FI.vest.FI_curve     = dJ_vest;                  % 8×361
        CueConflict2D_peak_FI.vest.FI_mean      = FI_vest_mean(:);          % 8×1
        CueConflict2D_peak_FI.vest.FI_mean_ste  = FI_vest_ste(:);           % 8×1
        % % 可选：存进结构体
        CueConflict2D_peak_FI.linmodel.byDelta.weights  = weights_delta;
        CueConflict2D_peak_FI.linmodel.byDelta.R2       = R2_delta;
        CueConflict2D_peak_FI.linmodel.byDelta.deltaSeq = delta;

       
        save(fullfile(OutputPath, [CellName '_FI_VIS_VEST.mat']), 'CueConflict2D_peak_FI');
        
        % —— 跨 cell 汇总：VIS ——
        Peak_FI_vis(nn-2).name         = name;
        Peak_FI_vis(nn-2).raw_mean     = new_resp_vis_comb;
        Peak_FI_vis(nn-2).raw_ste      = new_resp_vis_comb_ste;
        Peak_FI_vis(nn-2).aligned_mean = resp_vis_peak;
        Peak_FI_vis(nn-2).aligned_ste  = resp_vis_peak_ste;
        Peak_FI_vis(nn-2).fit_smoothed = smoothed_vis;
        Peak_FI_vis(nn-2).FI_curve     = dJ_vis;
        Peak_FI_vis(nn-2).FI_mean      = FI_vis_mean(:);
        Peak_FI_vis(nn-2).FI_mean_ste  = FI_vis_ste(:);
        
        % —— 跨 cell 汇总：VEST ——
        Peak_FI_vest(nn-2).name         = name;
        Peak_FI_vest(nn-2).raw_mean     = new_resp_vest_comb;
        Peak_FI_vest(nn-2).raw_ste      = new_resp_vest_comb_ste;
        Peak_FI_vest(nn-2).aligned_mean = resp_vest_peak;
        Peak_FI_vest(nn-2).aligned_ste  = resp_vest_peak_ste;
        Peak_FI_vest(nn-2).fit_smoothed = smoothed_vest;
        Peak_FI_vest(nn-2).FI_curve     = dJ_vest;
        Peak_FI_vest(nn-2).FI_mean      = FI_vest_mean(:);
        Peak_FI_vest(nn-2).FI_mean_ste  = FI_vest_ste(:);
        
        save(fullfile(OutputPath, 'VPS_FI_peak_VIS.mat' ),  'Peak_FI_vis');
        save(fullfile(OutputPath, 'VPS_FI_peak_VEST.mat'), 'Peak_FI_vest');


    end
end


