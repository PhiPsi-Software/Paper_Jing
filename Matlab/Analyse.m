
%% 1. 机构参数初始化
clear; close all; clc;

% 创建结果保存目录
if ~exist('results', 'dir')
    mkdir('results');
end

% 机构几何参数（单位：mm）
params = struct();
params.F1 = [0, 0]';       % 固定点F1
params.F2 = [725, 0]';     % 固定点F2
params.E = [106, 145]';       % 固定点E
params.A0 = [505, 0]';     % 滑块初始位置
params.G1_0 = [165, 120]';   % G1初始位置
params.G2_0 = [695, 120]';  % G2初始位置

% 关键修改：定义比例系数
params.k_B = 0.696;        % B点比例系数 (320 = 50 + 0.675*400)
params.k_C = 0.490;          % C点比例系数 (250 = 50 + 0.5*400)

% 计算B点和C点初始位置（确保在G1G2直线上）
vec_G = params.G2_0 - params.G1_0;
params.B0 = params.G1_0 + params.k_B * vec_G;
params.C0 = params.G1_0 + params.k_C * vec_G;

% 计算杆件长度（必须基于几何约束）
params.L_AB = norm(params.B0 - params.A0);  % AB杆长
params.L_EC = norm(params.C0 - params.E);   % EC杆长
params.L_G = norm(params.G2_0 - params.G1_0); % G1G2杆长

% 验证几何关系
fprintf('机构参数初始化完成:\n');
fprintf('G1初始位置: [%.1f, %.1f] mm\n', params.G1_0(1), params.G1_0(2));
fprintf('G2初始位置: [%.1f, %.1f] mm\n', params.G2_0(1), params.G2_0(2));
fprintf('B初始位置: [%.1f, %.1f] mm\n', params.B0(1), params.B0(2));
fprintf('C初始位置: [%.1f, %.1f] mm\n', params.C0(1), params.C0(2));
fprintf('AB杆长: %.2f mm\n', params.L_AB);
fprintf('EC杆长: %.2f mm\n', params.L_EC);
fprintf('G1G2杆长: %.2f mm\n', params.L_G);
fprintf('B点比例系数: %.3f\n', params.k_B);
fprintf('C点比例系数: %.3f\n\n', params.k_C);

% 运动参数
params.xA_start = 505;     % 滑块起始位置
params.xA_end = 113;        % 滑块目标位置
params.t_total = 4;        % 运动总时间(秒)
params.n_points = 500;     % 轨迹点数

% 物理参数
params.mass = 0.5;         % 等效质量(kg)
params.gravity = 9.81;     % 重力加速度(m/s²)

%% 2. 初始位置验证
try
    last_solution = []; % 初始化解状态追踪变量
    [G1, G2, B, C, last_solution] = forward_kinematics(params.xA_start, params, last_solution);
    
    fprintf('=== 初始位置验证 ===\n');
    fprintf('滑块位置: [%.1f, 0.0] mm\n', params.xA_start);
    fprintf('G1 位置: [%.1f, %.1f] mm (期望: [50.0, 50.0])\n', G1(1), G1(2));
    fprintf('G2 位置: [%.1f, %.1f] mm (期望: [450.0, 50.0])\n', G2(1), G2(2));
    fprintf('B 点位置: [%.1f, %.1f] mm (期望: [%.1f, %.1f])\n', B(1), B(2), params.B0(1), params.B0(2));
    fprintf('C 点位置: [%.1f, %.1f] mm (期望: [%.1f, %.1f])\n\n', C(1), C(2), params.C0(1), params.C0(2));
    
    % 保存初始位置数据
    initial_data = struct(...
        'xA', params.xA_start, ...
        'G1', G1, ...
        'G2', G2, ...
        'B', B, ...
        'C', C);
    save('results/initial_position.mat', 'initial_data');
catch ME
    fprintf('初始位置验证失败: %s\n', ME.message);
    return;
end

%% 3. 运动规划与正运动学分析
fprintf('开始运动学分析...\n');
t = linspace(0, params.t_total, params.n_points)';
dt = t(2) - t(1);

% 初始化变量
xA = zeros(params.n_points, 1);
vA = zeros(params.n_points, 1);
aA = zeros(params.n_points, 1);
G1 = zeros(params.n_points, 2);
G2 = zeros(params.n_points, 2);
B_pts = zeros(params.n_points, 2);
C_pts = zeros(params.n_points, 2);
vG1 = zeros(params.n_points, 2);
aG1 = zeros(params.n_points, 2);
vG2 = zeros(params.n_points, 2);
aG2 = zeros(params.n_points, 2);

% 初始位置
xA(1) = params.xA_start;
last_solution = []; % 重置解状态追踪
[G1(1, :), G2(1, :), B_pts(1, :), C_pts(1, :), last_solution] = forward_kinematics(xA(1), params, last_solution);

% 主循环
for i = 1:params.n_points
    % 滑块运动规划
    [xA(i), vA(i), aA(i)] = motion_plan(t(i), params.t_total, params.xA_start, params.xA_end);
    
    % 正运动学求解（带容错）
    try
        [G1(i, :), G2(i, :), B_pts(i, :), C_pts(i, :), last_solution] = forward_kinematics(xA(i), params, last_solution);
    catch ME
        % 使用上一次有效位置
        if i > 1
            G1(i, :) = G1(i-1, :);
            G2(i, :) = G2(i-1, :);
            B_pts(i, :) = B_pts(i-1, :);
            C_pts(i, :) = C_pts(i-1, :);
            fprintf('位置求解失败 (i=%d, xA=%.1f): %s\n', i, xA(i), ME.message);
        else
            % 使用初始位置
            G1(i, :) = params.G1_0';
            G2(i, :) = params.G2_0';
            B_pts(i, :) = params.B0';
            C_pts(i, :) = params.C0';
        end
    end
    
    % 数值微分计算速度和加速度
    if i > 1
        dt_val = t(i) - t(i-1);
        vG1(i, :) = (G1(i, :) - G1(i-1, :)) / dt_val;
        vG2(i, :) = (G2(i, :) - G2(i-1, :)) / dt_val;
        
        if i > 2
            aG1(i, :) = (vG1(i, :) - vG1(i-1, :)) / dt_val;
            aG2(i, :) = (vG2(i, :) - vG2(i-1, :)) / dt_val;
        end
    end
end

% 加速度平滑处理
aG1 = smoothdata(aG1, 1, 'gaussian', 15);
aG2 = smoothdata(aG2, 1, 'gaussian', 15);

% 计算运动学能量
kinetic_energy = 0.5 * params.mass * (vecnorm(vG1, 2, 2).^2);
potential_energy = params.mass * params.gravity * (G1(:, 2)/1000); % 转换为米
total_energy = kinetic_energy + potential_energy;

% 保存运动学数据
motion_data = struct(...
    't', t, ...
    'xA', xA, 'vA', vA, 'aA', aA, ...
    'G1', G1, 'vG1', vG1, 'aG1', aG1, ...
    'G2', G2, 'vG2', vG2, 'aG2', aG2, ...
    'B', B_pts, 'C', C_pts, ...
    'kinetic_energy', kinetic_energy, ...
    'potential_energy', potential_energy, ...
    'total_energy', total_energy, ...
    'params', params);

save('results/motion_data.mat', 'motion_data');
fprintf('运动学分析完成，数据已保存\n');

%% 4. 结果可视化
% 4.1 滑块运动状态
figure('Name', '滑块运动状态', 'Position', [100, 100, 1200, 800]);
subplot(3,1,1);
plot(t, xA, 'b', 'LineWidth', 2);
title('滑块位置');
xlabel('时间 (s)');
ylabel('位置 (mm)');
grid on;

subplot(3,1,2);
plot(t, vA, 'r', 'LineWidth', 2);
title('滑块速度');
xlabel('时间 (s)');
ylabel('速度 (mm/s)');
grid on;

subplot(3,1,3);
plot(t, aA, 'g', 'LineWidth', 2);
title('滑块加速度');
xlabel('时间 (s)');
ylabel('加速度 (mm/s^2)');
grid on;
saveas(gcf, 'results/slider_motion.png');

% 4.2 G1点运动状态
figure('Name', 'G1点运动状态', 'Position', [100, 100, 1200, 1000]);
subplot(3,2,1);
plot(t, G1(:,1), 'b', 'LineWidth', 2);
title('G1点X坐标');
xlabel('时间 (s)');
ylabel('x (mm)');
grid on;

subplot(3,2,2);
plot(t, G1(:,2), 'r', 'LineWidth', 2);
title('G1点Y坐标');
xlabel('时间 (s)');
ylabel('y (mm)');
grid on;

subplot(3,2,3);
plot(t, vecnorm(vG1, 2, 2), 'm', 'LineWidth', 2);
title('G1点速度大小');
xlabel('时间 (s)');
ylabel('速度 (mm/s)');
grid on;

subplot(3,2,4);
plot(t, vecnorm(aG1, 2, 2), 'c', 'LineWidth', 2);
title('G1点加速度大小');
xlabel('时间 (s)');
ylabel('加速度 (mm/s^2)');
grid on;

subplot(3,2,[5,6]);
plot(G1(:,1), G1(:,2), 'LineWidth', 2);
hold on;
plot(G1(1,1), G1(1,2), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
plot(G1(end,1), G1(end,2), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
title('G1点运动轨迹');
xlabel('x (mm)');
ylabel('y (mm)');
axis equal;
grid on;
legend('轨迹', '起点', '终点', 'Location', 'best');
saveas(gcf, 'results/G1_motion.png');

% 4.3 G2点运动状态
figure('Name', 'G2点运动状态', 'Position', [100, 100, 1200, 600]);
subplot(2,2,1);
plot(t, G2(:,1), 'b', 'LineWidth', 2);
title('G2点X坐标');
xlabel('时间 (s)');
ylabel('x (mm)');
grid on;

subplot(2,2,2);
plot(t, vecnorm(vG2, 2, 2), 'm', 'LineWidth', 2);
title('G2点速度大小');
xlabel('时间 (s)');
ylabel('速度 (mm/s)');
grid on;

subplot(2,2,3);
plot(t, vecnorm(aG2, 2, 2), 'c', 'LineWidth', 2);
title('G2点加速度大小');
xlabel('时间 (s)');
ylabel('加速度 (mm/s^2)');
grid on;

subplot(2,2,4);
plot(G2(:,1), G2(:,2), 'LineWidth', 2);
title('G2点运动轨迹');
xlabel('x (mm)');
ylabel('y (mm)');
axis equal;
grid on;
saveas(gcf, 'results/G2_motion.png');

% 4.4 机构能量分析
figure('Name', '机构能量分析', 'Position', [100, 100, 1000, 600]);
plot(t, kinetic_energy, 'b', 'LineWidth', 2);
hold on;
plot(t, potential_energy, 'r', 'LineWidth', 2);
plot(t, total_energy, 'k', 'LineWidth', 2);
title('机构能量变化');
xlabel('时间 (s)');
ylabel('能量 (J)');
legend('动能', '势能', '总能量', 'Location', 'best');
grid on;
saveas(gcf, 'results/energy_analysis.png');

% 执行动画
animate_mechanism(t, xA, G1, G2, B_pts, C_pts, params);

%% 5. 运动学数据导出
fprintf('\n===== 关键运动学指标 =====\n');
fprintf('滑块移动距离: %.1f mm\n', abs(params.xA_start - params.xA_end));
fprintf('G2点移动距离: %.1f mm\n', abs(G2(1,1) - G2(end,1)));
fprintf('G1点最大高度: %.1f mm\n', max(G1(:,2)));
fprintf('G1点最大速度: %.1f mm/s\n', max(vecnorm(vG1, 2, 2)));
fprintf('G1点最大加速度: %.1f mm/s²\n', max(vecnorm(aG1, 2, 2)));
fprintf('运动时间: %.1f s\n\n', params.t_total);

% 生成综合报告
report_filename = 'results/motion_summary_report.txt';
fid = fopen(report_filename, 'w');

fprintf(fid, '公交车门机构运动学分析报告\n');
fprintf(fid, '生成日期: %s\n\n', datetime("now"));

fprintf(fid, '===== 机构参数 =====\n');
fprintf(fid, '固定点 F1: [%.1f, %.1f] mm\n', params.F1(1), params.F1(2));
fprintf(fid, '固定点 F2: [%.1f, %.1f] mm\n', params.F2(1), params.F2(2));
fprintf(fid, '固定点 E: [%.1f, %.1f] mm\n', params.E(1), params.E(2));
fprintf(fid, 'AB杆长度: %.2f mm\n', params.L_AB);
fprintf(fid, 'EC杆长度: %.2f mm\n', params.L_EC);
fprintf(fid, 'G1G2杆长度: %.2f mm\n', params.L_G);
fprintf(fid, 'C点比例系数: %.3f\n', params.k_C);
fprintf(fid, 'B点比例系数: %.3f\n', params.k_B);
fprintf(fid, '滑块起始位置: %.1f mm\n', params.xA_start);
fprintf(fid, '滑块目标位置: %.1f mm\n', params.xA_end);
fprintf(fid, '运动时间: %.1f s\n\n', params.t_total);

fprintf(fid, '===== 运动学指标 =====\n');
fprintf(fid, '滑块移动距离: %.1f mm\n', abs(params.xA_start - params.xA_end));
fprintf(fid, 'G2点移动距离: %.1f mm\n', abs(G2(1,1) - G2(end,1)));
fprintf(fid, 'G1点最大高度: %.1f mm\n', max(G1(:,2)));
fprintf(fid, 'G1点最大速度: %.1f mm/s\n', max(vecnorm(vG1, 2, 2)));
fprintf(fid, 'G1点最大加速度: %.1f mm/s²\n', max(vecnorm(aG1, 2, 2)));
fprintf(fid, '机构最大动能: %.4f J\n', max(kinetic_energy));
fprintf(fid, '机构最大势能: %.4f J\n', max(potential_energy));

fclose(fid);
fprintf('运动学分析报告已保存到 %s\n', report_filename);

fprintf('\n======= 分析完成 =======\n');
fprintf('所有结果已保存到 results 目录\n');

%% ========================================================================
% 所有函数定义
% ========================================================================

function [G1, G2, B, C, last_solution] = forward_kinematics(xA, params, last_solution)
    % 约束方程
    function F = constraints(X)
        % X = [xG1, yG1, xG2]
        xG1 = X(1);
        yG1 = X(2);
        xG2 = X(3);
        yG2 = 120;  % G2的y坐标固定为120
        
        % 计算向量G1G2
        vec_G = [xG2 - xG1; yG2 - yG1];
        len_G = norm(vec_G);
        
        % 计算B点和C点位置
        B_pt = [xG1; yG1] + params.k_B * vec_G;
        C_pt = [xG1; yG1] + params.k_C * vec_G;
        
        % 约束方程
        F = zeros(3, 1);
        F(1) = len_G - params.L_G;                    % G1G2长度约束
        F(2) = norm(B_pt - [xA; 0]) - params.L_AB;    % AB长度约束
        F(3) = norm(C_pt - params.E) - params.L_EC;   % EC长度约束
    end

    % 初始猜测 (基于前一位置或初始位置)
    if ~isempty(last_solution)
        X0 = last_solution;
    else
        X0 = [params.G1_0(1), params.G1_0(2), params.G2_0(1)]; % [xG1, yG1, xG2]
    end
    
    % 求解约束方程
    options = optimoptions('fsolve', 'Display', 'off', 'Algorithm', 'levenberg-marquardt',...
                          'FunctionTolerance', 1e-6, 'StepTolerance', 1e-6,...
                          'MaxIterations', 1000, 'MaxFunctionEvaluations', 3000);
    
    [X_sol, ~, exitflag] = fsolve(@constraints, X0, options);
    
    % 验证求解结果
    if exitflag <= 0
        % 求解失败时使用几何近似法
        warning('正运动学求解失败 (xA=%.1f)，使用几何近似法', xA);
        
        % 几何近似解法
        G2_approx = [810; 120]; % 111111111111111初始假设
        
        % 迭代求解
        max_iter = 120;
        for iter = 1:max_iter
            % 计算G1位置
            vec_G2G1 = [xA - G2_approx(1); 0 - G2_approx(2)];
            vec_G2G1 = vec_G2G1/norm(vec_G2G1) * params.L_G;
            G1_approx = G2_approx + vec_G2G1;
            
            % 计算C点位置
            C_approx = G1_approx + params.k_C*(G2_approx - G1_approx);
            
            % 检查EC长度
            ec_error = norm(C_approx - params.E) - params.L_EC;
            if abs(ec_error) < 1e-3
                break;
            end
            
            % 调整G2位置 (根据误差方向调整)
            G2_approx(1) = G2_approx(1) - 0.1 * ec_error;
            
            % 确保G2在合理范围内
            if G2_approx(1) < 0 || G2_approx(1) > 500
                G2_approx(1) = max(0, min(500, G2_approx(1)));
            end
        end
        
        if iter == max_iter
            warning('几何近似法未收敛 (xA=%.1f, 误差=%.2f)', xA, ec_error);
        end
        
        % 计算B点位置
        B_approx = G1_approx + params.k_B*(G2_approx - G1_approx);
        
        % 返回近似解
        G1 = G1_approx;
        G2 = G2_approx;
        B = B_approx;
        C = C_approx;
        
        % 保存为下次初始猜测
        last_solution = [G1_approx(1); G1_approx(2); G2_approx(1)];
        return;
    end
    
    % 解析结果
    xG1 = X_sol(1);
    yG1 = X_sol(2);
    xG2 = X_sol(3);
    yG2 = 120;
    
    G1 = [xG1; yG1];
    G2 = [xG2; yG2];
    
    % 计算B点和C点
    vec_G = G2 - G1;
    B = G1 + params.k_B * vec_G;
    C = G1 + params.k_C * vec_G;
    
    % 保存当前解作为下次初始猜测
    last_solution = [xG1; yG1; xG2];
end

function [xA, vA, aA] = motion_plan(t, t_total, xA_start, xA_end)
    % 归一化时间
    tau = min(max(t / t_total, 0), 1);
    
    % 五次多项式系数
    displacement = xA_end - xA_start;
    a0 = xA_start;
    a1 = 0;
    a2 = 0;
    a3 = 10 * displacement;
    a4 = -15 * displacement;
    a5 = 6 * displacement;
    
    % 位置
    xA = a0 + a1*tau + a2*tau^2 + a3*tau^3 + a4*tau^4 + a5*tau^5;
    
    % 速度
    vA = (a1 + 2*a2*tau + 3*a3*tau^2 + 4*a4*tau^3 + 5*a5*tau^4) / t_total;
    
    % 加速度
    aA = (2*a2 + 6*a3*tau + 12*a4*tau^2 + 20*a5*tau^3) / (t_total^2);
end

function animate_mechanism(t, xA, G1, G2, B, C, params) % 添加params参数
    % 创建动画窗口
    fig = figure('Name', '机构运动动画', 'Position', [200, 200, 1000, 800]);
    ax = axes('Parent', fig);
    
    % 设置坐标轴范围
    x_min = min([G1(:,1); G2(:,1); params.F1(1); params.E(1)]) - 20;
    x_max = max([G1(:,1); G2(:,1); params.F2(1)]) + 20;
    y_min = min([G1(:,2); 0]) - 20;
    y_max = max([G1(:,2); params.E(2); 80]) + 20;
    axis(ax, [x_min, x_max, y_min, y_max]);
    grid on;
    hold on;
    title('公交车门机构运动动画');
    xlabel('x (mm)');
    ylabel('y (mm)');
    
    % 绘制固定点
    plot(ax, params.F1(1), params.F1(2), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
    plot(ax, params.F2(1), params.F2(2), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
    plot(ax, params.E(1), params.E(2), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
    
    % 绘制导轨 (滚珠丝杠)
    plot(ax, [params.F1(1), params.F2(1)], [0, 0], 'k-', 'LineWidth', 2);
    
    % 初始化运动部件
    slider = plot(ax, 0, 0, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
    link_AB = line(ax, [0, 0], [0, 0], 'Color', 'b', 'LineWidth', 2);
    link_G1G2 = line(ax, [0, 0], [0, 0], 'Color', [0, 0.6, 0], 'LineWidth', 3);
    link_EC = line(ax, [0, 0], [0, 0], 'Color', 'm', 'LineWidth', 2);
    point_G1 = plot(ax, 0, 0, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
    point_G2 = plot(ax, 0, 0, 'mo', 'MarkerSize', 8, 'MarkerFaceColor', 'm');
    point_B = plot(ax, 0, 0, 'bo', 'MarkerSize', 6, 'MarkerFaceColor', 'b');
    point_C = plot(ax, 0, 0, 'co', 'MarkerSize', 6, 'MarkerFaceColor', 'c');
    
    % 轨迹
    trace_G1 = plot(ax, G1(1,1), G1(1,2), 'r-', 'LineWidth', 1);
    
    % 动画循环
    n_frames = min(100, length(t));
    frame_step = max(1, floor(length(t)/n_frames));
    
    for i = 1:frame_step:length(t)
        % 更新滑块位置
        set(slider, 'XData', xA(i), 'YData', 0);
        
        % 更新杆件位置
        set(link_AB, 'XData', [xA(i), B(i,1)], 'YData', [0, B(i,2)]);
        set(link_G1G2, 'XData', [G1(i,1), G2(i,1)], 'YData', [G1(i,2), G2(i,2)]);
        set(link_EC, 'XData', [params.E(1), C(i,1)], 'YData', [params.E(2), C(i,2)]);
        
        % 更新关键点位置
        set(point_G1, 'XData', G1(i,1), 'YData', G1(i,2));
        set(point_G2, 'XData', G2(i,1), 'YData', G2(i,2));
        set(point_B, 'XData', B(i,1), 'YData', B(i,2));
        set(point_C, 'XData', C(i,1), 'YData', C(i,2));
        
        % 更新轨迹
        set(trace_G1, 'XData', G1(1:i,1), 'YData', G1(1:i,2));
        
        % 添加时间信息
        time_text = sprintf('时间: %.2f s (%.0f%%)', t(i), i/length(t)*100);
        if i == 1
            text_handle = text(ax, x_min+10, y_max-20, time_text, 'FontSize', 12);
        else
            set(text_handle, 'String', time_text);
        end
        
        % 添加机构状态信息
        status_text = sprintf('滑块位置: %.1f mm\nG1位置: [%.1f, %.1f] mm', xA(i), G1(i,1), G1(i,2));
        if i == 1
            status_handle = text(ax, x_min+10, y_max-50, status_text, 'FontSize', 10);
        else
            set(status_handle, 'String', status_text);
        end
        
        drawnow;
        pause(0.05);
    end
    
    % 保存动画
    saveas(gcf, 'results/mechanism_animation.png');
end