%% -----------------------------------------------------------------------
% 1. LOAD DATA
% -----------------------------------------------------------------------
% 분석할 파일 패턴 설정
file_info = dir('telemetry_log_*.csv'); 
file_names = {file_info.name};
num_files = length(file_names);

if num_files == 0
    error('CSV 파일을 찾을 수 없습니다. 파일명을 확인하세요.');
end

fprintf('총 %d개의 등속 구간 파일을 로드했습니다.\n', num_files);

% 상수 설정
air_density = 1.18;
gravity = 9.81;
frontal_area = 1.0; 
m_est = 240;
eta_drivetrain = 0.97; 

COL_SPEED = 'Speed (km/h)';  
COL_POWER = 'Power (W)'; 

v_avg_list = zeros(1, num_files);
p_avg_list = zeros(1, num_files);

%% -----------------------------------------------------------------------
% 2. calculate mean (에러 수정 버전)
% -----------------------------------------------------------------------
for i = 1:num_files
    opts = detectImportOptions(file_names{i});
    opts.VariableNamingRule = 'preserve';
    T_sub = readtable(file_names{i}, opts);
    
    % 열 데이터를 가져옴
    raw_speed = T_sub.(COL_SPEED);
    raw_power = T_sub.(COL_POWER);
    
    % [수정 포인트] 만약 데이터가 셀(Cell)이나 문자열이라면 숫자로 변환
    if iscell(raw_speed) || isstring(raw_speed)
        raw_speed = str2double(raw_speed);
    end
    if iscell(raw_power) || isstring(raw_power)
        raw_power = str2double(raw_power);
    end
    
    % 이제 숫자가 되었으므로 mean 계산 가능
    v_avg_list(i) = mean(raw_speed, 'omitnan');
    p_avg_list(i) = mean(raw_power, 'omitnan');
    
    % 변환 과정에서 숫자가 아닌 문자가 있어 NaN이 된 경우를 체크 (선택사항)
    if isnan(v_avg_list(i)) || isnan(p_avg_list(i))
        fprintf('경고: [%s] 파일에 숫자가 아닌 데이터가 포함되어 있습니다.\n', file_names{i});
    end
end

%% -----------------------------------------------------------------------
% 3. Raw Data Regression (전체 데이터 직접 계산)
% -----------------------------------------------------------------------
% 단위 변환 및 X, Y 축 정의
v_ms = v_avg_list / 3.6;
X_raw = v_ms.^2; % 속도의 제곱 (x축)
Y_raw = (p_avg_list * eta_drivetrain) ./ v_ms; % 저항력 (y축)

% 행렬 연산 (Y = aX + b)
% NaN이나 Inf가 섞여 있을 경우를 대비해 필터링
valid_idx = ~isnan(X_raw) & ~isnan(Y_raw) & ~isinf(Y_raw);
X_final = X_raw(valid_idx);
Y_final = Y_raw(valid_idx);

X_matrix = [X_final', ones(length(X_final), 1)]; 
beta = X_matrix \ Y_final'; % 최소제곱법 실행

% 결정계수(R^2) 계산
Y_pred = X_matrix * beta;           
SS_res = sum((Y_final' - Y_pred).^2);     
SS_tot = sum((Y_final - mean(Y_final)).^2);     
R_squared = 1 - (SS_res / SS_tot);  

% 물리 계수 추출
Cd_est  = (2 * beta(1)) / (air_density * frontal_area);
Crr_est = beta(2) / (m_est * gravity);

%% -----------------------------------------------------------------------
% 4. Results & Visualization
% -----------------------------------------------------------------------
fprintf('\n========================================\n');
fprintf('전체 데이터 회귀 분석 결과\n');
fprintf('사용된 데이터 포인트: %d 개\n', length(X_final));
fprintf('----------------------------------------\n');
fprintf('Cd (공기저항 계수)  : %.4f\n', Cd_est);
fprintf('Crr (구름저항 계수) : %.5f\n', Crr_est);
fprintf('결정계수 (R^2)      : %.4f\n', R_squared);
fprintf('========================================\n');

figure('Color', 'w');
% 모든 데이터 포인트 (빨간 원)
plot(X_final, Y_final, 'ro', 'MarkerSize', 6, 'LineWidth', 1); hold on;

% 회귀 분석 피팅 라인 (파란 실선)
v_sq_plot = linspace(min(X_final)*0.8, max(X_final)*1.2, 100);
y_fit_plot = beta(1)*v_sq_plot + beta(2);
plot(v_sq_plot, y_fit_plot, 'b-', 'LineWidth', 2.5);

grid on;
xlabel('v^2 (Speed Squared) [m^2/s^2]');
ylabel('Force (P*eta/v) [N]');
title(['Raw Data Steady-State Analysis (R^2 = ', num2str(R_squared, '%.4f'), ')']);
legend('Measured Raw Data', 'Linear Regression Fit', 'Location', 'best');