%% -----------------------------------------------------------------------
% 1. LOAD DATA
% -----------------------------------------------------------------------
file_info = dir('SteadyState_*.csv'); 
file_names = {file_info.name};
num_files = length(file_names);

if num_files == 0
    error('조건에 맞는 CSV 파일을 찾을 수 없습니다. 작업 폴더를 확인하세요.');
end

fprintf('총 %d개의 등속 구간 파일을 찾았습니다. 분석을 시작합니다...\n', num_files);

COL_SPEED = 'Speed (km/h)';  
COL_POWER = 'Motor Power In (W)';
COL_SPEED = 'Speed (km/h)';  
COL_POWER = 'Motor Power In (W)'; 

% 물리 상수
air_density = 1.18;
gravity = 9.81;
frontal_area = 1.0; 
m_est = 240;
eta_drivetrain = 0.97; % 구동계 효율

v_avg_list = zeros(1, length(file_names));
p_avg_list = zeros(1, length(file_names));

%% -----------------------------------------------------------------------
% 2. calculate mean
% -----------------------------------------------------------------------
for i = 1:length(file_names)
    % 특수문자가 포함된 열 이름을 유지하기 위해 옵션 추가
    opts = detectImportOptions(file_names{i});
    opts.VariableNamingRule = 'preserve';
    T_sub = readtable(file_names{i}, opts);
    
    % 평균 계산
    v_avg_list(i) = mean(T_sub.(COL_SPEED), 'omitnan');
    p_avg_list(i) = mean(T_sub.(COL_POWER), 'omitnan');
    
    fprintf('파일 [%s] 분석 완료: 평균 %.2f km/h, %.2f W\n', ...
            file_names{i}, v_avg_list(i), p_avg_list(i));
end

%% -----------------------------------------------------------------------
% 3. 그룹핑(Binning) 기반s 회귀 분석
% -----------------------------------------------------------------------
v_ms = v_avg_list / 3.6;
Y_all = (p_avg_list * eta_drivetrain) ./ v_ms; % 전체 저항력 (N)
v_kmh_all = v_avg_list; % 전체 속도 (km/h)

% 1. 속도 대역(Bin) 설정 (예: 30km/h부터 80km/h까지 5km/h 단위)
speed_bins = 30:5:90; 

binned_X = [];
binned_Y = [];

fprintf('\n=== 속도 대역별 중앙값 그룹핑 진행 ===\n');

for v = speed_bins
    % 현재 속도 대역(v-2.5 ~ v+2.5)에 해당하는 데이터만 추출
    mask = (v_kmh_all >= v-2.5) & (v_kmh_all < v+2.5);
    num_points = sum(mask);
    
    % 해당 대역에 데이터가 5개 이상일 때만 유의미한 그룹으로 인정
    if num_points >= 5
        % X값은 평균, Y값(Force)은 극단값을 무시하는 '중앙값(Median)' 사용
        x_val = mean(v_ms(mask))^2; 
        y_val = median(Y_all(mask)); 
        
        binned_X(end+1) = x_val;
        binned_Y(end+1) = y_val;
        
        fprintf('%d km/h 대역 : 데이터 %4d개 -> 중앙값 Force %.2f N\n', v, num_points, y_val);
    end
end

X_matrix = [binned_X', ones(length(binned_X), 1)]; 
beta = X_matrix \ binned_Y'; 

% 3. 결정계수(R^2) 계산 (그룹핑된 데이터 기준)
Y_pred = X_matrix * beta;           
SS_res = sum((binned_Y' - Y_pred).^2);     
SS_tot = sum((binned_Y - mean(binned_Y)).^2);     
R_squared = 1 - (SS_res / SS_tot);  

% 4. 물리 계수 추출
Cd_est  = (2 * beta(1)) / (air_density * frontal_area);
Crr_est = beta(2) / (m_est * gravity);

%% -----------------------------------------------------------------------
% 결과 시각화
% -----------------------------------------------------------------------
figure;
plot(v_ms.^2, Y_all, 'o', 'Color', [0.8 0.8 0.8], 'MarkerSize', 4); hold on;
plot(binned_X, binned_Y, 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');

v_plot_sq = linspace(min(binned_X)*0.8, max(binned_X)*1.2, 100);
y_fit = beta(1)*v_plot_sq + beta(2);
plot(v_plot_sq, y_fit, 'b-', 'LineWidth', 3);

grid on;
xlabel('v^2 (Speed Squared)');
ylabel('Force (P*eta/v) [N]');
title(sprintf('Binned Steady-State Analysis (R^2 = %.4f)', R_squared));
legend('Raw Data (Hills & Wind)', 'Binned Median (Flat & Calm)', 'Physical Model Fit', 'Location', 'best');
%% -----------------------------------------------------------------------
% 4. results
% -----------------------------------------------------------------------
fprintf('\n========================================\n');
fprintf('최종 추정 결과\n');
fprintf('Cd (공기저항 계수)  : %.4f\n', Cd_est);
fprintf('Crr (구름저항 계수) : %.5f\n', Crr_est);
fprintf('결정계수 (R^2)      : %.4f\n', R_squared);
fprintf('========================================\n');

% 그래프 확인
figure;
plot(X, Y, 'ro', 'MarkerSize', 10, 'LineWidth', 2); hold on;
v_plot = linspace(min(v_ms)*0.8, max(v_ms)*1.2, 100);
y_fit = beta(1)*(v_plot.^2) + beta(2);
plot(v_plot.^2, y_fit, 'b--', 'LineWidth', 1.5);
grid on;
xlabel('v^2 (Speed Squared)');
ylabel('Force (P*eta/v) [N]');
title(['Steady-State Analysis (R^2 = ', num2str(R_squared, '%.4f'), ')']);
legend('Measured Data', 'Physical Model Fit', 'Location', 'best');