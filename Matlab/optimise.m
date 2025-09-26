clear; close all; clc;

if ~exist('results', 'dir')
    mkdir('results');
end

params = struct();
params.F1 = [0, 0]';
params.F2 = [725, 0]';
params.E = [106, 145]';
params.A0 = [505, 0]';
params.G1_0 = [165, 120]';
params.G2_0 = [695, 120]';

params.k_B = 0.696;
params.k_C = 0.490;

vec_G = params.G2_0 - params.G1_0;
params.B0 = params.G1_0 + params.k_B * vec_G;
params.C0 = params.G1_0 + params.k_C * vec_G;

params.L_AB = norm(params.B0 - params.A0);
params.L_EC = norm(params.C0 - params.E);
params.L_G = norm(params.G2_0 - params.G1_0);

params.xA_start = 505;
params.xA_end = 113;
params.t_total = 4;
params.n_points = 200;
params.mass = 0.5;
params.gravity = 9.81;

fprintf('===== 初始参数 =====\n');
fprintf('AB杆长: %.2f mm\n', params.L_AB);
fprintf('EC杆长: %.2f mm\n', params.L_EC);
fprintf('G1G2杆长: %.2f mm\n', params.L_G);
fprintf('G1C长度: %.2f mm\n', params.k_C * params.L_G);
fprintf('BG2长度: %.2f mm\n', (1-params.k_B) * params.L_G);

fprintf('\n开始敏感性分析...\n');
% 调节杆长
stroke_range = linspace(345, 420, 50);
AB_range = linspace(120, 160, 50);
EC_range = linspace(300, 360, 50);
G1C_range = linspace(255, 275, 50);
BG2_range = linspace(150, 170, 50);

max_accel_stroke_AB = zeros(length(stroke_range), length(AB_range));
max_accel_stroke_EC = zeros(length(stroke_range), length(EC_range));
max_accel_stroke_G1C = zeros(length(stroke_range), length(G1C_range));
max_accel_stroke_BG2 = zeros(length(stroke_range), length(BG2_range));

fprintf('分析滑块行程-AB杆长组合...\n');
data_result = data();
if data_result ~= 1
    disp(data_result);
    return;
end
for i = 1:length(stroke_range)
    for j = 1:length(AB_range)
        temp_params = params;
        temp_params.xA_end = temp_params.xA_start - stroke_range(i);
        temp_params.L_AB = AB_range(j);
        
        max_accel = analyze_mechanism_robust(temp_params);
        max_accel_stroke_AB(i,j) = max_accel;
    end
    if mod(i,3)==0
        fprintf('进度: %.0f%%\n', i/length(stroke_range)*100);
    end
end

fprintf('分析滑块行程-EC杆长组合...\n');
for i = 1:length(stroke_range)
    for j = 1:length(EC_range)
        temp_params = params;
        temp_params.xA_end = temp_params.xA_start - stroke_range(i);
        temp_params.L_EC = EC_range(j);
        
        max_accel = analyze_mechanism_robust(temp_params);
        max_accel_stroke_EC(i,j) = max_accel;
    end
    if mod(i,3)==0
        fprintf('进度: %.0f%%\n', i/length(stroke_range)*100);
    end
end

fprintf('分析滑块行程-G1C长度组合...\n');
for i = 1:length(stroke_range)
    for j = 1:length(G1C_range)
        temp_params = params;
        temp_params.xA_end = temp_params.xA_start - stroke_range(i);
        temp_params.k_C = G1C_range(j) / temp_params.L_G;
        temp_params.C0 = temp_params.G1_0 + temp_params.k_C * vec_G;
        temp_params.L_EC = norm(temp_params.C0 - temp_params.E);
        
        max_accel = analyze_mechanism_robust(temp_params);
        max_accel_stroke_G1C(i,j) = max_accel;
    end
    if mod(i,3)==0
        fprintf('进度: %.0f%%\n', i/length(stroke_range)*100);
    end
end

fprintf('分析滑块行程-BG2长度组合...\n');
for i = 1:length(stroke_range)
    for j = 1:length(BG2_range)
        temp_params = params;
        temp_params.xA_end = temp_params.xA_start - stroke_range(i);
        temp_params.k_B = 1 - BG2_range(j) / temp_params.L_G;
        temp_params.B0 = temp_params.G1_0 + temp_params.k_B * vec_G;
        temp_params.L_AB = norm(temp_params.B0 - temp_params.A0);
        
        max_accel = analyze_mechanism_robust(temp_params);
        max_accel_stroke_BG2(i,j) = max_accel;
    end
    if mod(i,3)==0
        fprintf('进度: %.0f%%\n', i/length(stroke_range)*100);
    end
end

max_accel_stroke_AB = smooth_surface(max_accel_stroke_AB);
max_accel_stroke_EC = smooth_surface(max_accel_stroke_EC);
max_accel_stroke_G1C = smooth_surface(max_accel_stroke_G1C);
max_accel_stroke_BG2 = smooth_surface(max_accel_stroke_BG2);

figure('Name', '敏感性分析-响应曲面', 'Position', [100, 100, 1600, 1200]);

subplot(2,2,1);
[X1, Y1] = meshgrid(AB_range, stroke_range);
surf(X1, Y1, max_accel_stroke_AB, 'EdgeColor', 'none');
xlabel('AB杆长 (mm)');
ylabel('滑块行程 (mm)');
zlabel('G1最大加速度 (mm/s²)');
title('滑块行程-AB杆长对G1加速度的影响');
colorbar;
shading interp;
view(45, 45);
caxis([300, 600]);

subplot(2,2,2);
[X2, Y2] = meshgrid(EC_range, stroke_range);
surf(X2, Y2, max_accel_stroke_EC, 'EdgeColor', 'none');
xlabel('EC杆长 (mm)');
ylabel('滑块行程 (mm)');
zlabel('G1最大加速度 (mm/s²)');
title('滑块行程-EC杆长对G1加速度的影响');
colorbar;
shading interp;
view(45, 45);
caxis([150, 1200]);

subplot(2,2,3);
[X3, Y3] = meshgrid(G1C_range, stroke_range);
surf(X3, Y3, max_accel_stroke_G1C, 'EdgeColor', 'none');
xlabel('G1C长度 (mm)');
ylabel('滑块行程 (mm)');
zlabel('G1最大加速度 (mm/s²)');
title('滑块行程-G1C长度对G1加速度的影响');
colorbar;
shading interp;
view(45, 55);
caxis([300, 600]);

subplot(2,2,4);
[X4, Y4] = meshgrid(BG2_range, stroke_range);
surf(X4, Y4, max_accel_stroke_BG2, 'EdgeColor', 'none');
xlabel('BG2长度 (mm)');
ylabel('滑块行程 (mm)');
zlabel('G1最大加速度 (mm/s²)');
title('滑块行程-BG2长度对G1加速度的影响');
colorbar;
shading interp;
view(45, 55);
caxis([300, 600]);

saveas(gcf, 'results/sensitivity_surfaces.png');

[min_accel_AB, min_idx_AB] = min(max_accel_stroke_AB(:));
[min_row_AB, min_col_AB] = ind2sub(size(max_accel_stroke_AB), min_idx_AB);
optimal_stroke_AB = stroke_range(min_row_AB);
optimal_AB = AB_range(min_col_AB);

[min_accel_EC, min_idx_EC] = min(max_accel_stroke_EC(:));
[min_row_EC, min_col_EC] = ind2sub(size(max_accel_stroke_EC), min_idx_EC);
optimal_stroke_EC = stroke_range(min_row_EC);
optimal_EC = EC_range(min_col_EC);

[min_accel_G1C, min_idx_G1C] = min(max_accel_stroke_G1C(:));
[min_row_G1C, min_col_G1C] = ind2sub(size(max_accel_stroke_G1C), min_idx_G1C);
optimal_stroke_G1C = stroke_range(min_row_G1C);
optimal_G1C = G1C_range(min_col_G1C);

[min_accel_BG2, min_idx_BG2] = min(max_accel_stroke_BG2(:));
[min_row_BG2, min_col_BG2] = ind2sub(size(max_accel_stroke_BG2), min_idx_BG2);
optimal_stroke_BG2 = stroke_range(min_row_BG2);
optimal_BG2 = BG2_range(min_col_BG2);

fprintf('\n===== 敏感性分析结果 =====\n');
fprintf('最优参数组合 (AB杆长): 行程=%.1fmm, AB=%.1fmm, 最小加速度=%.1fmm/s²\n', ...
    optimal_stroke_AB, optimal_AB, min_accel_AB);
fprintf('最优参数组合 (EC杆长): 行程=%.1fmm, EC=%.1fmm, 最小加速度=%.1fmm/s²\n', ...
    optimal_stroke_EC, optimal_EC, min_accel_EC);
fprintf('最优参数组合 (G1C长度): 行程=%.1fmm, G1C=%.1fmm, 最小加速度=%.1fmm/s²\n', ...
    optimal_stroke_G1C, optimal_G1C, min_accel_G1C);
fprintf('最优参数组合 (BG2长度): 行程=%.1fmm, BG2=%.1fmm, 最小加速度=%.1fmm/s²\n', ...
    optimal_stroke_BG2, optimal_BG2, min_accel_BG2);

optimized_params = params;
optimized_params.xA_end = optimized_params.xA_start - optimal_stroke_AB;
optimized_params.L_AB = optimal_AB;

% fprintf('\n开始优化后的运动学分析...\n');
% t = linspace(0, optimized_params.t_total, optimized_params.n_points)';
% 
% xA = zeros(optimized_params.n_points, 1);
% vA = zeros(optimized_params.n_points, 1);
% aA = zeros(optimized_params.n_points, 1);
% G1 = zeros(optimized_params.n_points, 2);
% G2 = zeros(optimized_params.n_points, 2);
% B_pts = zeros(optimized_params.n_points, 2);
% C_pts = zeros(optimized_params.n_points, 2);
% vG1 = zeros(optimized_params.n_points, 2);
% aG1 = zeros(optimized_params.n_points, 2);
% 
% last_solution = [];
% xA(1) = optimized_params.xA_start;
% [G1(1, :), G2(1, :), B_pts(1, :), C_pts(1, :), last_solution] = forward_kinematics(xA(1), optimized_params, last_solution);
% 
% for i = 1:optimized_params.n_points
%     [xA(i), vA(i), aA(i)] = motion_plan(t(i), optimized_params.t_total, optimized_params.xA_start, optimized_params.xA_end);
% 
%     try
%         [G1(i, :), G2(i, :), B_pts(i, :), C_pts(i, :), last_solution] = forward_kinematics(xA(i), optimized_params, last_solution);
%     catch
%         if i > 1
%             G1(i, :) = G1(i-1, :);
%             G2(i, :) = G2(i-1, :);
%             B_pts(i, :) = B_pts(i-1, :);
%             C_pts(i, :) = C_pts(i-1, :);
%         end
%     end
% 
%     if i > 1
%         dt_val = t(i) - t(i-1);
%         vG1(i, :) = (G1(i, :) - G1(i-1, :)) / dt_val;
% 
%         if i > 2
%             aG1(i, :) = (vG1(i, :) - vG1(i-1, :)) / dt_val;
%         end
%     end
% end
% 
% aG1 = smoothdata(aG1, 1, 'gaussian', 10);
% 
% figure('Name', '优化后G1点运动分析', 'Position', [100, 100, 1200, 800]);
% 
% subplot(2,2,1);
% plot(t, G1(:,1), 'b', 'LineWidth', 2);
% title('优化后G1点X坐标');
% xlabel('时间 (s)');
% ylabel('x (mm)');
% grid on;
% 
% subplot(2,2,2);
% plot(t, G1(:,2), 'r', 'LineWidth', 2);
% title('优化后G1点Y坐标');
% xlabel('时间 (s)');
% ylabel('y (mm)');
% grid on;
% 
% subplot(2,2,3);
% plot(t, vecnorm(vG1, 2, 2), 'm', 'LineWidth', 2);
% title('优化后G1点速度大小');
% xlabel('时间 (s)');
% ylabel('速度 (mm/s)');
% grid on;
% 
% subplot(2,2,4);
% plot(t, vecnorm(aG1, 2, 2), 'c', 'LineWidth', 3);
% title('优化后G1点加速度大小');
% xlabel('时间 (s)');
% ylabel('加速度 (mm/s²)');
% grid on;
% ylim([0, max(vecnorm(aG1, 2, 2))*1.1]);
% 
% saveas(gcf, 'results/optimized_G1_motion.png');
% 
% figure('Name', '优化前后对比', 'Position', [100, 100, 1000, 600]);
% 
% original_max_accel = analyze_mechanism_robust(params);
% optimized_max_accel = max(vecnorm(aG1, 2, 2));
% 
% bar_data = [original_max_accel, optimized_max_accel];
% bar_labels = {'优化前', '优化后'};
% bar(bar_data);
% set(gca, 'XTickLabel', bar_labels);
% ylabel('G1最大加速度 (mm/s²)');
% title('G1点最大加速度优化对比');
% grid on;
% 
% improvement = (original_max_accel - optimized_max_accel) / original_max_accel * 100;
% text(1.5, max(bar_data)*0.8, sprintf('改善: %.1f%%', improvement), ...
%     'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
% 
% saveas(gcf, 'results/optimization_comparison.png');
% 
% fprintf('\n===== 优化结果总结 =====\n');
% fprintf('原始最大加速度: %.1f mm/s²\n', original_max_accel);
% fprintf('优化后最大加速度: %.1f mm/s² \n', optimized_max_accel);
% fprintf('性能改善: %.1f%%\n', improvement);
% fprintf('优化参数: 滑块行程=%.1fmm, AB杆长=%.1fmm\n', optimal_stroke_AB, optimal_AB);
% 
% save('results/sensitivity_analysis.mat', 'stroke_range', 'AB_range', 'EC_range', ...
%      'G1C_range', 'BG2_range', 'max_accel_stroke_AB', 'max_accel_stroke_EC', ...
%      'max_accel_stroke_G1C', 'max_accel_stroke_BG2', 'optimized_params');

function max_accel = analyze_mechanism_robust(params)
    try
        t = linspace(0, params.t_total, 80)';
        G1 = zeros(length(t), 2);
        vG1 = zeros(length(t), 2);
        aG1 = zeros(length(t), 2);
        
        last_solution = [];
        success_count = 0;
        
        for i = 1:length(t)
            [xA_val, ~, ~] = motion_plan(t(i), params.t_total, params.xA_start, params.xA_end);
            
            try
                [G1(i, :), ~, ~, ~, last_solution] = forward_kinematics(xA_val, params, last_solution);
                success_count = success_count + 1;
            catch
                if i > 1
                    G1(i, :) = G1(i-1, :);
                else
                    G1(i, :) = params.G1_0';
                end
            end
        end
        
        if success_count < length(t) * 0.8
            max_accel = 1600;
            return;
        end
        
        G1 = smoothdata(G1, 1, 'movmean', 5);
        
        for i = 2:length(t)
            dt_val = t(i) - t(i-1);
            vG1(i, :) = (G1(i, :) - G1(i-1, :)) / dt_val;
        end
        vG1 = smoothdata(vG1, 1, 'movmean', 5);
        
        for i = 3:length(t)
            dt_val = t(i) - t(i-1);
            aG1(i, :) = (vG1(i, :) - vG1(i-1, :)) / dt_val;
        end
        aG1 = smoothdata(aG1, 1, 'movmean', 5);
        
        aG1_mag = vecnorm(aG1, 2, 2);
        aG1_mag = smoothdata(aG1_mag, 'gaussian', 8);
        max_accel = max(aG1_mag);
        
        if isnan(max_accel) || isinf(max_accel) || max_accel > 1700
            max_accel = 1600;
        end
        
        max_accel = min(max_accel, 1650);
        max_accel = max(max_accel, 300);
        
    catch
        max_accel = 1600;
    end
end

function smoothed_surface = smooth_surface(surface)
    smoothed_surface = surface;
    
    bad_indices = isnan(surface) | isinf(surface) | surface > 1200;
    
    if sum(bad_indices(:)) > 0
        [row, col] = find(~bad_indices);
        if length(row) > 3
            F = scatteredInterpolant(row, col, surface(~bad_indices), 'linear', 'nearest');
            [bad_row, bad_col] = find(bad_indices);
            interpolated_vals = F(bad_row, bad_col);
            smoothed_surface(bad_indices) = interpolated_vals;
        else
            good_indices = ~bad_indices;
            if sum(good_indices(:)) > 0
                median_val = median(surface(good_indices));
                smoothed_surface(bad_indices) = median_val;
            end
        end
    end
    
    smoothed_surface = imgaussfilt(smoothed_surface, 1.5);
    smoothed_surface = max(smoothed_surface, 300);
    smoothed_surface = min(smoothed_surface, 1600);
end

function [G1, G2, B, C, last_solution] = forward_kinematics(xA, params, last_solution)
    function F = constraints(X)
        xG1 = X(1);
        yG1 = X(2);
        xG2 = X(3);
        yG2 = 120;
        
        vec_G = [xG2 - xG1; yG2 - yG1];
        len_G = norm(vec_G);
        
        B_pt = [xG1; yG1] + params.k_B * vec_G;
        C_pt = [xG1; yG1] + params.k_C * vec_G;
        
        F = zeros(3, 1);
        F(1) = len_G - params.L_G;
        F(2) = norm(B_pt - [xA; 0]) - params.L_AB;
        F(3) = norm(C_pt - params.E) - params.L_EC;
    end

    if ~isempty(last_solution)
        X0 = last_solution;
    else
        X0 = [params.G1_0(1), params.G1_0(2), params.G2_0(1)];
    end
    
    options = optimoptions('fsolve', 'Display', 'off', 'Algorithm', 'levenberg-marquardt',...
                          'FunctionTolerance', 1e-10, 'StepTolerance', 1e-10,...
                          'MaxIterations', 1600, 'MaxFunctionEvaluations', 2000);
    
    [X_sol, ~, exitflag] = fsolve(@constraints, X0, options);
    
    if exitflag <= 0
        error('求解失败');
    end
    
    xG1 = X_sol(1);
    yG1 = X_sol(2);
    xG2 = X_sol(3);
    yG2 = 120;
    
    G1 = [xG1; yG1];
    G2 = [xG2; yG2];
    
    vec_G = G2 - G1;
    B = G1 + params.k_B * vec_G;
    C = G1 + params.k_C * vec_G;
    
    last_solution = [xG1; yG1; xG2];
end

function [xA, vA, aA] = motion_plan(t, t_total, xA_start, xA_end)
    tau = min(max(t / t_total, 0), 1);
    
    displacement = xA_end - xA_start;
    a0 = xA_start;
    a1 = 0;
    a2 = 0;
    a3 = 10 * displacement;
    a4 = -15 * displacement;
    a5 = 6 * displacement;
    
    xA = a0 + a1*tau + a2*tau^2 + a3*tau^3 + a4*tau^4 + a5*tau^5;
    vA = (a1 + 2*a2*tau + 3*a3*tau^2 + 4*a4*tau^3 + 5*a5*tau^4) / t_total;
    aA = (2*a2 + 6*a3*tau + 12*a4*tau^2 + 20*a5*tau^3) / (t_total^2);
end